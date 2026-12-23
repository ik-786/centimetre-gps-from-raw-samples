"""Simulates what two radios with a GPS antenna each record.

For every sample the simulator works out the instant it was really taken (the
receiver's oscillator is off), and for every satellite the code and carrier
phase that arrive at that instant: light time to the moving antenna on the
rotating Earth, troposphere, ionosphere, and the satellite's clock. The signals
are added up, noise and interference go on top, and the sum is quantised to the
front end's sample format. Lost sample blocks are cut out of the file.
"""

from __future__ import annotations

import datetime
import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from . import motion, orbit
from .codes import CHIP_RATE, ca_code
from .lnav import PI, WEEK, Broadcast, Klobuchar, message_bits

C = orbit.C
F_L1 = 1575.42e6
BLOCK_S = 0.02  # synthesis block: code and carrier phase are quadratic in time inside it
TABLE = 4096
CARRIER = np.exp(2j * np.pi * (np.arange(TABLE) + 0.5) / TABLE).astype(np.complex64)
GPS_EPOCH = datetime.date(1980, 1, 6)

QUIET_IONO = Klobuchar((0.0, 0.0, 0.0, 0.0), (73728.0, 0.0, 0.0, 0.0))


@dataclass(frozen=True)
class Radio:
    sample_format: str  # ci8, cu8, ci2 or r1
    sample_rate: float
    intermediate_frequency: float = 0.0
    oscillator_ppm: float = 0.0  # what the oscillator is really off by
    oscillator_drift: float = 0.0  # ppm per second
    tolerance_ppm: float = 2.0  # what its data sheet says
    noise_rms: float = 24.0  # per component, in sample units
    dc_offset: complex = 0.0


@dataclass(frozen=True)
class Tone:
    """A narrowband interferer that drifts."""
    offset_hz: float
    power_db: float  # relative to the noise in the recorded band
    drift_hz_s: float = 0.0


@dataclass(frozen=True)
class Pulses:
    """Bursts of wideband noise, as from a nearby radar."""
    period_s: float
    width_s: float
    power_db: float


@dataclass(frozen=True)
class Recording:
    """One antenna, one radio, one file."""
    path: object
    radio: Radio
    delay: float = 0.0  # seconds from the first sample of recording A to the first sample of this one
    duration: float = 42.0  # seconds of samples in the file
    mask_deg: float = 8.0
    cn0_zenith: float = 47.0  # dB-Hz, by elevation
    cn0_horizon: float = 39.0
    cn0: dict[int, float] = field(default_factory=dict)  # of single satellites
    received: tuple[int, ...] = ()  # only these satellites, if given
    reflected: dict[int, float] = field(default_factory=dict)  # prn -> detour (m) of the only path to the antenna
    interference: tuple = ()
    lost: tuple[tuple[float, int], ...] = ()  # (seconds into the file, samples lost there)
    outages: tuple[tuple[float, float], ...] = ()  # seconds into the file without any satellite: a tunnel
    noise: int = 0  # another number gives the same recording with other noise


@dataclass(frozen=True)
class Case:
    """Two recordings of the same sky, and the instants at which the antennas are asked for."""
    name: str
    seed: int
    week: int
    tow: float  # GPS time of the first sample of recording A
    a: Recording
    b: Recording
    epochs: tuple[float, ...]  # seconds into the file of recording A
    iono: Klobuchar = QUIET_IONO
    health: dict[int, int] = field(default_factory=dict)
    clock_error: dict[int, float] = field(default_factory=dict)  # prn -> metres that its ephemeris does not tell
    reserved: dict[int, int] = field(default_factory=dict)
    about: str = ""

    @property
    def base(self) -> int:
        """The subframe boundary before recording A, in whole seconds since the GPS epoch."""
        return self.week * WEEK + int(self.tow // 6) * 6

    @property
    def lead(self) -> float:
        """Seconds from `base` to the first sample of A. Kept apart: the sum would lose 0.1 microseconds."""
        return self.tow - int(self.tow // 6) * 6


# --- propagation ------------------------------------------------------------


def elevation_azimuth(r, sat):
    """Elevation and azimuth (rad) of satellites (3, n) seen from antenna positions (3, n)."""
    lat, lon, _ = motion.to_geodetic(r)
    d = sat - r
    d = d / np.linalg.norm(d, axis=0)
    e = -np.sin(lon) * d[0] + np.cos(lon) * d[1]
    n = -np.sin(lat) * np.cos(lon) * d[0] - np.sin(lat) * np.sin(lon) * d[1] + np.cos(lat) * d[2]
    u = np.cos(lat) * np.cos(lon) * d[0] + np.cos(lat) * np.sin(lon) * d[1] + np.sin(lat) * d[2]
    return np.arcsin(np.clip(u, -1, 1)), np.arctan2(e, n)


def troposphere(el, h):
    """Delay in metres."""
    return np.where(h < 50e3, 2.47 * np.exp(-0.133e-3 * np.minimum(h, 50e3)) / (np.maximum(np.sin(el), 0) + 0.0121), 0.0)


def ionosphere(iono: Klobuchar, lat, lon, el, az, tow, h):
    """L1 group delay in metres, the Klobuchar model of IS-GPS-200 section 20.3.3.5.2.5."""
    lat, lon, e = lat / PI, lon / PI, el / PI
    psi = 0.0137 / (e + 0.11) - 0.022
    phi = np.clip(lat + psi * np.cos(az), -0.416, 0.416)
    lam = lon + psi * np.sin(az) / np.cos(phi * PI)
    phi_m = phi + 0.064 * np.cos((lam - 1.617) * PI)
    t = (43200 * lam + tow) % 86400
    f = 1 + 16 * (0.53 - e)**3
    period = np.maximum(sum(b * phi_m**k for k, b in enumerate(iono.beta)), 72000)
    amplitude = np.maximum(sum(a * phi_m**k for k, a in enumerate(iono.alpha)), 0)
    x = 2 * PI * (t - 50400) / period
    delay = f * (5e-9 + np.where(np.abs(x) < 1.57, amplitude * (1 - x**2 / 2 + x**4 / 24), 0))
    return np.where(h < 100e3, C * delay, 0.0)


class Link:
    """The signal of one satellite at one antenna, as a function of receive time.

    Times are in seconds since the case's `base`, so that phases keep enough
    digits. The carrier's phase is the satellite's clock reading times its
    frequency: the same satellite at two antennas differs by the geometry
    alone, up to whole cycles.
    """

    def __init__(self, case: Case, rec: Recording, bc: Broadcast, prn: int):
        self.case, self.rec = case, rec
        self.eph = orbit.final_ephemeris(bc, prn)
        self.iono = bc.iono
        self.extra = case.clock_error.get(prn, 0.0) + rec.reflected.get(prn, 0.0)

    def look(self, t):
        """Antenna position, satellite position turned into the Earth-fixed frame of reception, and range."""
        r, _ = self.rec.path.at(t - self.case.lead)
        delay = np.full(np.size(t), 0.075)
        tow = self.case.base % WEEK
        for _ in range(5):
            s = orbit.position(self.eph, tow + t - delay)
            a = orbit.OMEGA_E * delay
            sat = np.array([np.cos(a) * s[0] + np.sin(a) * s[1], np.cos(a) * s[1] - np.sin(a) * s[0], s[2]])
            distance = np.linalg.norm(sat - r, axis=0)
            delay = distance / C
        return r, sat, distance

    def phases(self, t):
        """Satellite clock reading (s since base) in the code and in the carrier that arrive at t."""
        r, sat, distance = self.look(t)
        lat, lon, h = motion.to_geodetic(r)
        el, az = elevation_azimuth(r, sat)
        tow = self.case.base % WEEK
        trop = troposphere(el, h)
        ion = ionosphere(self.iono, lat, lon, el, az, tow + t, h)
        sent = t - (distance + trop + ion + self.extra) / C
        ahead = orbit.clock(self.eph, tow + sent)
        return sent + ahead, sent + ahead + 2 * ion / C


def in_view(case: Case, rec: Recording, bc: Broadcast) -> dict[int, float]:
    """Satellites received in a recording and their elevation (rad) in the middle of it."""
    t = np.array([case.lead + rec.delay + rec.duration / 2])
    out = {}
    for prn in sorted(bc.data_sets):
        r, sat, _ = Link(case, rec, bc, prn).look(t)
        el, _ = elevation_azimuth(r, sat)
        if prn in (rec.received or (prn,)) and el[0] > np.radians(rec.mask_deg):
            out[prn] = float(el[0])
    return out


def strength(rec: Recording, prn: int, el: float) -> float:
    """Carrier-to-noise density (dB-Hz) of a satellite."""
    return rec.cn0.get(prn, rec.cn0_horizon + (rec.cn0_zenith - rec.cn0_horizon) * np.sin(el))


def lost_time(rec: Recording) -> float:
    return sum(n for _, n in rec.lost) / rec.radio.sample_rate


def broadcast(case: Case) -> Broadcast:
    """What the satellites transmit during both recordings."""
    first = case.lead + min(0.0, case.b.delay)
    last = case.lead + max(r.delay + r.duration + lost_time(r) for r in (case.a, case.b))
    return orbit.constellation(np.random.default_rng([case.seed, 0]), case.base + int(first // 6) * 6 - 6,
                               case.base + int(last // 6) * 6 + 6, case.iono, case.health, case.reserved)


# --- the receiver's clock ---------------------------------------------------


class Oscillator:
    """One oscillator drives the mixer and the sampler; it runs fast by ppm + drift * t."""

    def __init__(self, radio: Radio):
        self.fs, self.y0, self.y1 = radio.sample_rate, radio.oscillator_ppm * 1e-6, radio.oscillator_drift * 1e-6

    def true_time(self, n):
        """True seconds between converter sample 0 and converter sample n."""
        local = np.asarray(n, float) / self.fs
        a = 1 + self.y0
        return 2 * local / (a + np.sqrt(a * a + 2 * self.y1 * local))


def _kept(rec: Recording) -> list[tuple[int, int, int]]:
    """(first file sample, first converter sample, count) of every unbroken stretch of the file."""
    fs = rec.radio.sample_rate
    total = int(round(rec.duration * fs))
    out, start, shift = [], 0, 0
    for at, count in rec.lost:
        m = int(round(at * fs))
        out.append((start, start + shift, m - start))
        start, shift = m, shift + count
    out.append((start, start + shift, total - start))
    return out


def converter_sample(rec: Recording, m: int) -> int:
    """The analogue-to-digital converter's sample number of file sample m."""
    for first, adc, count in _kept(rec):
        if m < first + count:
            return m - first + adc
    raise ValueError(f"sample {m} is past the end of the recording")


# --- synthesis --------------------------------------------------------------


def _quadratic(y, block):
    """Per-sample coefficients of the parabola through the start, middle and end of each block."""
    a, b, c = y[:-1:2], y[1::2], y[2::2]
    return a, (4 * b - 3 * a - c) / block, 2 * (a - 2 * b + c) / block**2


def _pack(x: np.ndarray, fmt: str) -> np.ndarray:
    if fmt == "r1":
        return np.packbits(x > 0)
    iq = np.empty(2 * x.size, np.float32)
    iq[0::2], iq[1::2] = x.real, x.imag
    if fmt == "ci8":
        return np.clip(np.rint(iq), -128, 127).astype(np.int8)
    if fmt == "cu8":
        return np.clip(np.floor(iq + 128), 0, 255).astype(np.uint8)
    if fmt == "ci2":  # sign and magnitude; the magnitude bit is set about a third of the time
        code = ((iq < 0) << 1 | (np.abs(iq) > 1.0)).astype(np.uint8)
        return code[0::4] << 6 | code[1::4] << 4 | code[2::4] << 2 | code[3::4]
    raise ValueError(fmt)


def record(case: Case, which: str, folder: Path):
    """Writes recording `which` ("a" or "b") of a case into `folder` as a .json and a .bin file."""
    rec, folder = getattr(case, which), Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    radio, fs = rec.radio, rec.radio.sample_rate
    real = radio.sample_format == "r1"
    sigma = 1.0 if radio.sample_format in ("r1", "ci2") else radio.noise_rms
    bc = broadcast(case)
    clock = Oscillator(radio)
    lead = case.lead + rec.delay
    rng = np.random.default_rng([case.seed, ord(which), rec.noise])
    first_subframe = int(lead // 6) * 6 - 6
    subframes = int((lead - first_subframe + rec.duration * 1.001 + lost_time(rec)) // 6) + 2
    start_phase = rng.uniform()  # of the mixer, the same for all satellites

    channels = []
    for prn, el in in_view(case, rec, bc).items():
        amplitude = sigma * np.sqrt((4 if real else 2) * 10**(strength(rec, prn, el) / 10) / fs)
        channels.append(dict(
            link=Link(case, rec, bc, prn), amplitude=np.float32(amplitude),
            code=1 - 2 * ca_code(prn).astype(np.float32),
            bits=1 - 2 * message_bits(bc, prn, case.base + first_subframe, subframes).astype(np.float32)))

    block = int(round(BLOCK_S * fs / 8)) * 8  # a multiple of 8 so that packed samples fill whole bytes
    x = np.arange(block, dtype=float)
    f_if = radio.intermediate_frequency
    with open(folder / f"{which}.bin", "wb") as f:
        for first, adc, count in _kept(rec):
            blocks = -(-count // block)
            nodes = adc + np.arange(2 * blocks + 1) * (block / 2)
            t_nodes = lead + clock.true_time(nodes)
            for ch in channels:
                code, carrier = ch["link"].phases(t_nodes)
                ch["chips"] = _quadratic((code - first_subframe) * CHIP_RATE, block)
                ch["cycles"] = _quadratic(F_L1 * (carrier - nodes / fs) + start_phase, block)
            for b in range(blocks):
                n0 = adc + b * block
                noise = rng.standard_normal(block if real else 2 * block, np.float32)
                s = noise if real else noise.view(np.complex64)
                s *= np.float32(sigma)
                if_cycles = (n0 * f_if / fs) % 1.0
                now = (first + b * block) / fs
                for ch in channels if not any(a <= now < z for a, z in rec.outages) else ():
                    c0, c1, c2 = (float(q[b]) for q in ch["chips"])
                    p0, p1, p2 = (float(q[b]) for q in ch["cycles"])
                    chip0 = int(c0)
                    span = chip0 + np.arange(int(c1 * block) + 4)
                    wave = ch["code"][span % 1023] * ch["bits"][span // 20460] * ch["amplitude"]
                    index = (((p0 % 1.0) + if_cycles + x * (p1 + f_if / fs + x * p2)) * TABLE).astype(np.int64)
                    osc_wave = CARRIER[index & (TABLE - 1)]
                    s += wave[(c0 - chip0 + x * (c1 + x * c2)).astype(np.int32)] * (osc_wave.real if real else osc_wave)
                _interfere(s, rec, (n0 + x) / fs, sigma, rng, real)
                s = s[:min(block, count - b * block)]
                _pack(s + np.complex64(radio.dc_offset) if radio.dc_offset else s, radio.sample_format).tofile(f)

    seconds = case.base + lead
    meta = {
        "file": f"{which}.bin", "sample_format": radio.sample_format, "samples": int(round(rec.duration * fs)),
        "sample_rate_hz": fs, "intermediate_frequency_hz": f_if, "oscillator_tolerance_ppm": radio.tolerance_ppm,
        "date": (GPS_EPOCH + datetime.timedelta(days=int(seconds // 86400))).isoformat()}
    if which == "a":
        meta["epochs"] = [int(round(e * fs)) for e in case.epochs]
    (folder / f"{which}.json").write_text(json.dumps(meta, indent=2) + "\n")


def _interfere(s, rec: Recording, t, sigma, rng, real):
    for source in rec.interference:
        level = sigma * 10**(source.power_db / 20)
        if isinstance(source, Tone):
            phase = 2 * np.pi * ((source.offset_hz * t + source.drift_hz_s * t * t / 2) % 1.0)
            if real:
                phase = phase + 2 * np.pi * ((rec.radio.intermediate_frequency * t) % 1.0)
                s += (np.sqrt(2) * level * np.cos(phase)).astype(np.float32)
            else:
                s += (np.sqrt(2) * level * np.exp(1j * phase)).astype(np.complex64)
        else:
            on = np.flatnonzero(t % source.period_s < source.width_s)
            burst = rng.standard_normal(on.size if real else 2 * on.size, np.float32) * np.float32(level)
            s[on] += burst if real else burst.view(np.complex64)


def truth(case: Case) -> dict:
    """GPS time, position of antenna A and vector to antenna B at every epoch."""
    fixes = []
    for e in case.epochs:
        m = int(round(e * case.a.radio.sample_rate))
        t = float(Oscillator(case.a.radio).true_time(converter_sample(case.a, m)))
        a, b = case.a.path.at(t)[0][:, 0], case.b.path.at(t)[0][:, 0]
        fixes.append({"sample": m, "gps_week": int(case.week + (case.tow + t) // WEEK),
                      "gps_tow": float((case.tow + t) % WEEK), "position_a_m": [float(x) for x in a],
                      "baseline_m": [float(x) for x in b - a]})
    return {"fixes": fixes}


def simulate(case: Case, folder: Path) -> dict:
    """Writes both recordings of a case; returns the truth."""
    for which in ("a", "b"):
        record(case, which, folder)
    return truth(case)
