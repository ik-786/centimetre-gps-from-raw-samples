"""The vector between two GPS antennas, from the raw samples of two radios that know nothing of each other.

    python baseline.py CASE_DIR OUTPUT_JSON

Each recording goes through a complete GPS receiver, and what comes out of the
two is compared by carrier phase:

    Capture        reads samples, blanks pulses and removes narrowband interference
    Search         finds satellites: code phase and Doppler, over a frequency range
                   wide enough for the oscillator and for an antenna in orbit
    Channel        tracks one satellite, 20 ms coherently, and keeps every
                   millisecond's correlation
    breaks         finds the places where the recorder lost samples
    Stretch        one satellite over an unbroken stretch of samples: data bits,
                   subframes, and from them the satellite's clock and the carrier
                   phase at any sample
    Side           one recording: ephemerides, and the readings of all satellites
    Indoor         the same for an antenna that hears next to nothing, with the
                   message, orbits and time from the other recording
    Pair           both antennas at one instant: positions from the code, without
                   the satellites that are unhealthy, duplicated or inconsistent
                   with the rest, and the differences of the carrier phases
    whole_cycles   finds how many whole wavelengths are in those differences
"""

from __future__ import annotations

import datetime
import itertools
import json
import sys
from pathlib import Path

import numpy as np

C = 299792458.0
F_L1 = 1575.42e6
CHIP_RATE = 1.023e6
MU = 3.986005e14
OMEGA_E = 7.2921151467e-5
F_REL = -4.442807633e-10
PI = 3.1415926535898
WEEK = 604800
WGS84_A = 6378137.0
WGS84_E2 = 0.0066943799901413165

SEARCH_MS = 300  # non-coherent integration of the search; 31 dB-Hz needs about this much
TABLE = 4096
WIPE = np.exp(-2j * np.pi * (np.arange(TABLE) + 0.5) / TABLE).astype(np.complex64)


# --- samples ----------------------------------------------------------------


class Capture:
    """The samples of a recording as numbers, cleaned of interference, in blocks of 2**16."""

    BLOCK = 1 << 16

    def __init__(self, folder: Path, which: str):
        self.meta = json.loads((folder / f"{which}.json").read_text())
        self.fmt = self.meta["sample_format"]
        self.fs = float(self.meta["sample_rate_hz"])
        self.f_if = float(self.meta["intermediate_frequency_hz"])
        self.samples = int(self.meta["samples"])
        self.raw = np.memmap(folder / self.meta["file"], np.uint8, "r")
        self.real = self.fmt == "r1"

    def _decode(self, a: int, b: int) -> np.ndarray:
        if self.fmt == "r1":
            bits = np.unpackbits(self.raw[a // 8:(b + 7) // 8])[:b - a]
            return bits.astype(np.float32) * 2 - 1
        if self.fmt == "ci2":
            codes = self.raw[a // 2:(b + 1) // 2]
            four = np.stack([codes >> 6, codes >> 4 & 3, codes >> 2 & 3, codes & 3], 1).reshape(-1)[:2 * (b - a)]
            return np.array([1, 3, -1, -3], np.float32)[four].view(np.complex64)
        two = np.asarray(self.raw[2 * a:2 * b])
        iq = two.view(np.int8).astype(np.float32) if self.fmt == "ci8" else two.astype(np.float32) - 127.5
        return iq.view(np.complex64)

    def block(self, k: int) -> np.ndarray:
        """Block k with unit mean power, blanked and notched."""
        x = self._decode(k * self.BLOCK, min((k + 1) * self.BLOCK, self.samples))
        if self.fmt in ("ci8", "cu8"):
            x = self._blank(x)
        x = self._notch(x)
        power = np.mean(np.abs(x)**2)
        return x / np.float32(np.sqrt(power)) if power > 0 else x

    @staticmethod
    def _blank(x: np.ndarray) -> np.ndarray:
        """Zeroes short stretches with far more power than the rest: radar pulses."""
        w = 32
        whole = x.size // w * w
        power = np.mean(np.abs(x[:whole]).reshape(-1, w)**2, 1)
        hot = power > 2.5 * np.median(power)
        if not hot.any() or hot.mean() > 0.5:
            return x
        hot = hot | np.roll(hot, 1) | np.roll(hot, -1)
        x = x.copy()
        x[:whole][np.repeat(hot, w)] = 0
        return x

    @staticmethod
    def _notch(x: np.ndarray) -> np.ndarray:
        """Removes spectral lines. Satellites are far below the noise, so a line is always interference."""
        spectrum = np.fft.fft(x)
        power = np.abs(spectrum)**2
        limit = 14 * np.median(power) / np.log(2)
        lines = power > limit
        if not lines.any():
            return x
        spectrum[lines] = 0
        y = np.fft.ifft(spectrum)
        return (y.real if np.isrealobj(x) else y).astype(x.dtype)

    def chunk(self, first: int, count: int) -> np.ndarray:
        last = -(-self.samples // self.BLOCK)
        return np.concatenate([self.block(k) for k in range(first, min(first + count, last))])


# --- codes ------------------------------------------------------------------

G2_TAPS = [(2, 6), (3, 7), (4, 8), (5, 9), (1, 9), (2, 10), (1, 8), (2, 9), (3, 10), (2, 3), (3, 4), (5, 6), (6, 7),
           (7, 8), (8, 9), (9, 10), (1, 4), (2, 5), (3, 6), (4, 7), (5, 8), (6, 9), (1, 3), (4, 6), (5, 7), (6, 8),
           (7, 9), (8, 10), (1, 6), (2, 7), (3, 8), (4, 9)]


def ca_code(prn: int) -> np.ndarray:
    g1, g2 = [1] * 10, [1] * 10
    a, b = G2_TAPS[prn - 1]
    out = []
    for _ in range(1023):
        out.append(1 - 2 * (g1[9] ^ g2[a - 1] ^ g2[b - 1]))
        g1 = [g1[2] ^ g1[9]] + g1[:9]
        g2 = [g2[1] ^ g2[2] ^ g2[5] ^ g2[7] ^ g2[8] ^ g2[9]] + g2[:9]
    return np.array(out, np.float32)


CODES = {prn: ca_code(prn) for prn in range(1, 33)}


# --- acquisition ------------------------------------------------------------


class Search:
    """Parallel code phase search over `ms` milliseconds of samples."""

    BINS = 2048  # 1 kHz bins kept around the carrier: the main lobe of the code's spectrum

    def __init__(self, cap: Capture, x: np.ndarray, ms: int):
        self.cap = cap
        self.n = int(round(cap.fs * 1e-3))
        self.ms = min(ms, x.size // self.n)
        self.block_s = self.n / cap.fs
        self.spectra = {}
        t = np.arange(self.n) / cap.fs
        blocks = x[:self.ms * self.n].reshape(self.ms, self.n)
        starts = np.arange(self.ms) * self.block_s
        for half in (0.0, 500.0):
            f = cap.f_if + half
            # Mixing with a frequency that restarts every block is enough: the sum over blocks is non-coherent.
            mixed = blocks * np.exp(-2j * np.pi * f * t).astype(np.complex64)
            self.spectra[half] = np.fft.fft(mixed, axis=1)
        self.starts = starts
        k = np.arange(-self.BINS // 2, self.BINS // 2)
        self.k = k
        chips = (np.arange(self.n) / cap.fs * CHIP_RATE).astype(int) % 1023
        self.replica = {p: np.conj(np.fft.fft(c[chips])[k % self.n]).astype(np.complex64) for p, c in CODES.items()}

    def best(self, prns, centre: float, span: float) -> dict[int, tuple[float, float, float]]:
        """prn -> (deviations above the noise, Doppler in Hz, code delay in s) of the strongest cell."""
        result = {p: (0.0, 0.0, 0.0) for p in prns}
        step = 500.0
        for i in range(int(np.floor((centre - span) / step)), int(np.ceil((centre + span) / step)) + 1):
            f = i * step
            half = f % 1000.0
            shift = int(round((f - half) / 1000.0 * self.block_s * 1000))
            y = self.spectra[half][:, (self.k + shift) % self.n]
            # The code runs fast by the Doppler, and a block may not be exactly one code period long.
            slip = self.starts * (1 + f / F_L1) - np.arange(self.ms) * 1e-3
            y = y * np.exp(-2j * np.pi * np.outer(slip, self.k / self.block_s)).astype(np.complex64)
            for p in prns:
                power = np.sum(np.abs(np.fft.ifft(y * self.replica[p], axis=1))**2, axis=0)
                j = int(np.argmax(power))
                noise = np.median(power)
                z = float((power[j] / noise - 1) * np.sqrt(self.ms))
                if z > result[p][0]:
                    result[p] = (z, f, j / self.BINS * self.block_s)
        return result


# --- tracking ---------------------------------------------------------------


class Channel:
    """Tracks one satellite from bit to bit.

    `phase` counts carrier cycles beyond the nominal intermediate frequency and
    `chip` is the code phase, in chips since the start of the bit, at sample
    `n`. One oscillator drives mixer and sampler, so code and carrier shift by
    the same fraction and the code can be steered by the carrier.

    Correlations are made for whole bits. The carrier loop runs over them once
    per bit for weak satellites, which need the long integration, and five
    times per bit for strong ones, which can then follow a rocket.
    """

    SPACING = 0.25  # chips between prompt and early or late
    STRONG = 100.0  # signal-to-noise ratio over a bit, 37 dB-Hz

    def __init__(self, cap: Capture, prn: int, n: int, chip: float, doppler: float, rate: float):
        self.cap, self.prn = cap, prn
        self.n, self.chip = n, chip
        self.phase, self.f, self.a = 0.0, doppler, rate
        code = np.tile(CODES[prn], 22)
        self.code4 = np.repeat(np.concatenate([code[1022:1023], code]), 4).astype(np.float32)
        self.log: list[tuple] = []  # n, chip, phase, f, a, phase error, code error, snr
        self.prompts: list[np.ndarray] = []
        self.lost_at: int | None = None

    def run(self, x: np.ndarray, origin: int):
        """Follows the signal through samples x, the first of which is number `origin`."""
        cap, fs = self.cap, self.cap.fs
        bit = 20e-3
        while self.lost_at is None:
            f_mid = self.f + self.a * bit / 2
            per_sample = CHIP_RATE / fs * (1 + f_mid / F_L1)
            count = int(np.ceil((20460 - self.chip) / per_sample))
            i = self.n - origin
            if i + count > x.size:
                return
            k = np.arange(count, dtype=float)
            start = (self.phase + self.n * cap.f_if / fs) % 1.0
            cycles = start + k * ((cap.f_if + self.f) / fs + k * (self.a / (2 * fs * fs)))
            y = x[i:i + count] * WIPE[(cycles * TABLE).astype(np.int64) & (TABLE - 1)]
            q = ((self.chip + k * per_sample) * 4).astype(np.int64) + 4
            pair = y.view(np.float32).reshape(count, 2)
            early = np.hypot(*(self.code4[q + 1] @ pair))
            late = np.hypot(*(self.code4[q - 1] @ pair))
            edges = np.ceil((1023 * np.arange(20) - self.chip) / per_sample).astype(int)
            edges[0] = 0
            ms = np.add.reduceat(y * self.code4[q], edges)
            total = ms.sum()
            snr = float(abs(total)**2 / count)
            phase_error = _costas(total)
            code_error = float((early - late) / max(early + late, 1e-9) * (1 - self.SPACING))
            self.log.append((self.n, self.chip, self.phase, self.f, self.a, phase_error, code_error, snr))
            self.prompts.append(ms)

            t = count / fs
            settling = len(self.log) < 25
            self.phase += self.f * t + self.a * t * t / 2
            self.f += self.a * t
            if len(self.log) < 12:
                self.f += 0.25 * float(np.angle(ms[10:].sum() * np.conj(ms[:10].sum())) / (2 * np.pi * bit / 2))
            strong = min(snr, self.log[-2][7] if len(self.log) > 1 else 0.0) > self.STRONG
            self._steer(ms, t, 5 if strong and not settling else 1, 0.55 if settling else 0.70)
            self.chip += count * per_sample - 20460 + (0.2 if settling else 0.03) * code_error
            self.n += count
            if len(self.log) >= 25 and np.mean([e[7] for e in self.log[-20:]]) < 4.0:
                self.lost_at = self.n
                self._trim()

    def _steer(self, ms: np.ndarray, t: float, steps: int, memory: float):
        """Corrects phase, frequency and rate by a critically damped third-order filter, `steps` times per bit."""
        dt = t / steps
        g1, g2, g3 = 1 - memory**3, 1.5 * (1 - memory)**2 * (1 + memory) / dt, (1 - memory)**3 / dt**2
        phase = f = a = 0.0  # what has to be added to the phase the correlations were made with
        for part in ms.reshape(steps, -1):
            error = _costas(part.sum() * np.exp(-2j * np.pi * (phase + f * dt / 2)))
            phase += f * dt + a * dt * dt / 2 + g1 * error
            f += a * dt + g2 * error
            a += g3 * error
        self.phase += phase
        self.f += f
        self.a += a

    def _trim(self):
        """Drops the intervals at the end in which the signal was already gone."""
        snr = np.array([e[7] for e in self.log])
        usual = np.median(snr)
        keep = len(snr)
        while keep and snr[max(0, keep - 3):keep].min() < 0.3 * usual:
            keep -= 1
        del self.log[keep:], self.prompts[keep:]


def _costas(z: complex) -> float:
    """Phase of a correlation in cycles, up to the half cycle a data bit may add."""
    return float(np.arctan2(z.imag * np.sign(z.real), abs(z.real)) / (2 * np.pi))


def lock_on(cap: Capture, x: np.ndarray, origin: int, prn: int, doppler: float, delay: float) -> Channel | None:
    """Refines a search result to a bit edge, a few hertz and a tenth of a chip, and starts a channel there."""
    fs = cap.fs
    ms = min(500, int(x.size / fs * 1000) - 2)
    per_sample = CHIP_RATE / fs * (1 + doppler / F_L1)
    n0 = int(np.ceil(delay * fs))
    count = int(ms * 1023 / per_sample)
    k = np.arange(count, dtype=float)
    cycles = (n0 * cap.f_if / fs) % 1.0 + k * ((cap.f_if + doppler) / fs)
    y = x[n0:n0 + count] * WIPE[(cycles * TABLE).astype(np.int64) & (TABLE - 1)]
    code = np.tile(CODES[prn], 2)
    best = (0.0,)
    t_ms = np.arange(ms) * 1e-3
    freqs = np.arange(-320.0, 321.0, 10.0)
    for offset in (-0.6, -0.3, 0.0, 0.3, 0.6):
        chips = (n0 / fs - delay) * CHIP_RATE + offset + k * per_sample
        whole = np.floor(chips).astype(np.int64)
        edges = np.searchsorted(chips, 1023.0 * np.arange(ms))
        edges[0] = 0
        p = np.add.reduceat(y * code[whole % 1023], edges)
        for rate in (-80.0, -40.0, 0.0, 40.0, 80.0):
            turned = p * np.exp(-2j * np.pi * (np.outer(freqs, t_ms) + rate * t_ms**2 / 2))
            sums = np.concatenate([np.zeros((freqs.size, 1)), np.cumsum(turned, 1)], 1)
            for edge in range(20):
                s = np.abs(sums[:, edge + 20::20] - sums[:, edge:-20:20][:, :sums[:, edge + 20::20].shape[1]])**2
                power = s.mean(1) / (20e-3 * fs)
                j = int(np.argmax(power))
                if power[j] > best[0]:
                    lo, hi = power[max(j - 1, 0)], power[min(j + 1, freqs.size - 1)]
                    bend = lo - 2 * power[j] + hi
                    fine = 0.5 * (lo - hi) / bend if bend else 0.0
                    best = (float(power[j]), offset, freqs[j] + 10.0 * np.clip(fine, -0.5, 0.5), rate, edge)
    if best[0] < 5.0:
        return None
    _, offset, df, rate, edge = best
    f = doppler + df
    # The first sample of the chosen bit, and the code phase there.
    chips0 = (n0 / fs - delay) * CHIP_RATE + offset
    first = int(np.ceil((1023.0 * edge - chips0) / per_sample))
    n = n0 + max(first, 0)
    chip = chips0 + (n - n0) * per_sample - 1023.0 * edge
    if chip < 0:
        n, chip = n + 1, chip + per_sample
    return Channel(cap, prn, origin + n, chip, f + rate * (n - n0) / fs, rate)


def track_all(cap: Capture) -> list[Channel]:
    """Runs the receiver over the whole capture. A satellite that is lost and found again gets a new channel."""
    per_chunk = max(1, int(round(cap.fs / cap.BLOCK)))
    overlap = int(np.ceil(0.045 * cap.fs / cap.BLOCK))
    blocks = -(-cap.samples // cap.BLOCK)
    tolerance = float(cap.meta["oscillator_tolerance_ppm"]) * 1e-6 * F_L1
    live: list[Channel] = []
    done: list[Channel] = []
    dropped: dict[int, tuple[float, float]] = {}  # prn -> (when it was lost, its last Doppler)
    centre, span, next_full = None, None, 0.0
    tail = cap.chunk(0, overlap)
    for b in range(0, blocks, per_chunk):
        origin = b * cap.BLOCK
        x = np.concatenate([tail] + ([cap.chunk(b + overlap, per_chunk)] if b + overlap < blocks else []))
        tail = x[per_chunk * cap.BLOCK:]
        now = origin / cap.fs
        if x.size >= 0.6 * cap.fs:
            missing = [p for p in range(1, 33) if p not in {c.prn for c in live}]
            found: dict[int, tuple[float, float, float]] = {}
            if centre is None:
                # Any strong satellite tells how far the oscillator is off, which narrows the search for the rest.
                wide = {p: r for p, r in Search(cap, x, 10).best(missing, 0.0, tolerance + 50e3).items() if r[0] > 20}
                strong = [f for _, f, _ in wide.values()] or [0.0]
                centre = (min(strong) + max(strong)) / 2
                span = max(8e3 if wide else tolerance + 8e3, (max(strong) - min(strong)) / 2 + 5e3)
                found.update(wide)
            if now >= next_full:
                next_full = now + 12.0
                found.update(Search(cap, x, SEARCH_MS).best([p for p in missing if p not in found], centre, span))
            else:
                again = [p for p in missing if p in dropped and (now - dropped[p][0] < 4.0 or int(now) % 4 == 0)]
                if again:
                    s = Search(cap, x, SEARCH_MS)
                    for p in again:
                        found.update(s.best([p], dropped[p][1], 600.0))
            for p, (z, f, delay) in found.items():
                channel = lock_on(cap, x, origin, p, f, delay) if z > 7.5 else None
                if channel:
                    live.append(channel)
        for c in live:
            c.run(x, origin)
            if c.lost_at is not None:
                done.append(c)
                if len(c.log) > 100:
                    dropped[c.prn] = (now, c.f)
        live = [c for c in live if c.lost_at is None]
    return [c for c in done + live if len(c.log) >= 60]


def breaks(channels: list[Channel]) -> list[int]:
    """Samples at which every carrier jumps at once: the recorder lost samples there.

    Most losses throw all channels off the code and end them. But when the lost
    samples amount to a whole number of milliseconds, the code phase does not
    change, the channels hold on, and only the carriers show it: for a few bits
    the phase errors of all satellites are larger than their noise.
    """
    if len(channels) < 4:
        return []
    fs = channels[0].cap.fs
    bit = 0.02 * fs
    last = max(c.log[-1][0] for c in channels)
    unrest = np.full((len(channels), int(last / bit) + 2), np.nan)
    for row, c in zip(unrest, channels):
        n = np.array([e[0] for e in c.log])
        error = np.array([e[5] for e in c.log])
        noise = 1.48 * np.median(np.abs(error[25:]))
        row[(n / bit).astype(int)[25:]] = np.minimum((error[25:] / noise)**2, 25.0)
    window = np.mean([unrest[:, i:unrest.shape[1] - 3 + i] for i in range(4)], axis=0)
    alive = np.sum(np.isfinite(window), 0)
    together = np.nan_to_num(np.nanmedian(np.where(alive >= 4, window, 0.0), axis=0))
    out: list[int] = []
    while together.size and together.max() > 3.5:
        i = int(np.argmax(together))
        out.append(int(i * bit))
        together[max(0, i - 25):i + 25] = 0
    return sorted(out)


# --- data message -----------------------------------------------------------

PARITY = ((0, (1, 2, 3, 5, 6, 10, 11, 12, 13, 14, 17, 18, 20, 23)), (1, (2, 3, 4, 6, 7, 11, 12, 13, 14, 15, 18, 19, 21, 24)),
          (0, (1, 3, 4, 5, 7, 8, 12, 13, 14, 15, 16, 19, 20, 22)), (1, (2, 4, 5, 6, 8, 9, 13, 14, 15, 16, 17, 20, 21, 23)),
          (1, (1, 3, 5, 6, 7, 9, 10, 14, 15, 16, 17, 18, 21, 22, 24)), (0, (3, 5, 6, 8, 9, 10, 11, 13, 15, 19, 22, 23, 24)))
PREAMBLE = np.array([1, 0, 0, 0, 1, 0, 1, 1])


def word(bits: np.ndarray, before: np.ndarray) -> int | None:
    """The 24 data bits of a 30-bit word, given the last two bits of the word before; None if parity fails."""
    d = bits[:24] ^ before[1]
    for i, (star, taps) in enumerate(PARITY):
        if (before[star] + sum(int(d[t - 1]) for t in taps)) % 2 != bits[24 + i]:
            return None
    return int("".join(map(str, d)), 2)


def field(words, start: int, length: int, signed: bool = False) -> int:
    """Bits start.. of a subframe, numbered from 1 as in the interface specification."""
    w, offset = divmod(start - 1, 30)
    value = words[w] >> (24 - offset - length) & ((1 << length) - 1)
    return value - (1 << length) if signed and value >> (length - 1) else value


def split_field(words, msb: int, lsb: int, signed: bool = True) -> int:
    value = field(words, msb, 8) << 24 | field(words, lsb, 24)
    return value - (1 << 32) if signed and value >> 31 else value


class Stretch:
    """One channel between two breaks: its data message, its satellite's clock and its carrier phase."""

    def __init__(self, channel: Channel, first: int, last: int):
        self.cap, self.prn = channel.cap, channel.prn
        log = np.array(channel.log[first:last])
        self.n, self.chip, self.phase, self.f, self.a, self.phase_error, self.code_error, self.snr = log.T
        self.power = float(np.median(self.snr))
        self.subframes: list[tuple] = []  # (time of week at its start, number, words, first bit, inverted)
        ms = np.concatenate(channel.prompts[first:last]).real
        cumulative = np.concatenate([[0], np.cumsum(ms)])
        _, self.edge = max((np.abs(np.diff(cumulative[e::20])).mean(), e) for e in range(20))
        soft = np.diff(cumulative[self.edge::20])
        self.bits = (soft < 0).astype(int)  # as received, perhaps all inverted
        self.zero = self._decode(self.bits)  # time of week at the first millisecond, by the satellite's clock

    def _decode(self, raw: np.ndarray) -> float | None:
        votes: dict[int, int] = {}
        found = []
        for b in range(raw.size - 60):
            head = raw[b:b + 8]
            flip = int(head[0] ^ 1)
            if ((head ^ flip) != PREAMBLE).any():
                continue
            bits = raw[b:b + 300] ^ flip
            before = np.array([0, 0])
            words = []
            for w in range(bits.size // 30):
                words.append(word(bits[30 * w:30 * w + 30], before))
                before = bits[30 * w + 28:30 * w + 30]
            if words[0] is None or words[1] is None or bits[58] or bits[59]:
                continue
            count, number = words[1] >> 7, words[1] >> 2 & 7
            start = (count - 1) % (WEEK // 6)
            if count >= WEEK // 6 or start % 5 + 1 != number:
                continue
            offset = (6000 * start - 20 * b) % (WEEK * 1000)  # milliseconds of week at bit 0
            found.append((offset, 6 * start, number, words, b, flip))
            votes[offset] = votes.get(offset, 0) + 1 + sum(v is not None for v in words[2:])
        if not votes:
            return None
        offset = max(votes, key=votes.get)
        self.subframes = [f[1:] for f in found if f[0] == offset]
        return (offset - self.edge) * 1e-3

    def covers(self, m: float) -> bool:
        return self.n[0] + 0.3 * self.cap.fs <= m <= self.n[-1] - 0.2 * self.cap.fs

    def inverted(self, m: float) -> int:
        """1 if the loop sits half a cycle off at sample m. The subframe that m lies in, or the nearest, tells."""
        bit = (np.interp(m, self.n, np.arange(self.n.size)) * 20 - self.edge) / 20
        return min(self.subframes, key=lambda f: max(f[3] - bit, bit - f[3] - 10 * len(f[2]) * 3, 0))[4]

    def read(self, m: float) -> tuple[float, float]:
        """The satellite's clock (time of week) in the code, and the carrier phase (cycles), at sample m.

        The phase counts from an unknown whole number; the half cycle that a
        carrier loop cannot see is resolved by the preamble.
        """
        fs = self.cap.fs
        t = (self.n + 0.01 * fs - m) / fs
        near = np.abs(t) < (0.14 if self.power > 200 else 0.32)
        middle = self.phase + self.f * 0.01 + self.a * 0.5e-4 + self.phase_error
        base = self.phase[near][0]
        phase = float(np.polyfit(t[near], middle[near] - base, 3)[3] + base)
        near = np.abs(self.n - m) < 6.0 * fs
        since = 20e-3 * np.arange(self.n.size) + (self.chip + self.code_error) / CHIP_RATE
        # Carry every code measurement to sample m along the carrier, then average.
        at_m = since + (m - self.n) / fs + (phase - self.phase) / F_L1
        return self.zero + float(np.mean(at_m[near])), phase + 0.5 * self.inverted(m)


# --- orbits -----------------------------------------------------------------


def ephemeris(one, two, three) -> dict:
    """Clock and orbit parameters from the words of subframes 1 to 3."""
    f, s = field, split_field
    return dict(
        week=f(one, 61, 10), health=f(one, 77, 6), tgd=f(one, 197, 8, True) * 2.0**-31, toc=f(one, 219, 16) * 16.0,
        af2=f(one, 241, 8, True) * 2.0**-55, af1=f(one, 249, 16, True) * 2.0**-43, af0=f(one, 271, 22, True) * 2.0**-31,
        crs=f(two, 69, 16, True) * 2.0**-5, dn=f(two, 91, 16, True) * 2.0**-43 * PI, m0=s(two, 107, 121) * 2.0**-31 * PI,
        cuc=f(two, 151, 16, True) * 2.0**-29, e=s(two, 167, 181, False) * 2.0**-33, cus=f(two, 211, 16, True) * 2.0**-29,
        sqrta=s(two, 227, 241, False) * 2.0**-19, toe=f(two, 271, 16) * 16.0,
        cic=f(three, 61, 16, True) * 2.0**-29, omega0=s(three, 77, 91) * 2.0**-31 * PI,
        cis=f(three, 121, 16, True) * 2.0**-29, i0=s(three, 137, 151) * 2.0**-31 * PI,
        crc=f(three, 181, 16, True) * 2.0**-5, omega=s(three, 197, 211) * 2.0**-31 * PI,
        omegadot=f(three, 241, 24, True) * 2.0**-43 * PI, idot=f(three, 279, 14, True) * 2.0**-43 * PI)


def half_week(t):
    return (t + WEEK / 2) % WEEK - WEEK / 2


def satellite(eph: dict, t):
    """Earth-fixed position (3, ...) and clock offset at GPS time of week t."""
    tk = half_week(t - eph["toe"])
    m = eph["m0"] + (np.sqrt(MU) / eph["sqrta"]**3 + eph["dn"]) * tk
    e = m
    for _ in range(10):
        e = e - (e - eph["e"] * np.sin(e) - m) / (1 - eph["e"] * np.cos(e))
    phi = np.arctan2(np.sqrt(1 - eph["e"]**2) * np.sin(e), np.cos(e) - eph["e"]) + eph["omega"]
    s2, c2 = np.sin(2 * phi), np.cos(2 * phi)
    u = phi + eph["cus"] * s2 + eph["cuc"] * c2
    r = eph["sqrta"]**2 * (1 - eph["e"] * np.cos(e)) + eph["crs"] * s2 + eph["crc"] * c2
    i = eph["i0"] + eph["idot"] * tk + eph["cis"] * s2 + eph["cic"] * c2
    node = eph["omega0"] + (eph["omegadot"] - OMEGA_E) * tk - OMEGA_E * eph["toe"]
    x, y = r * np.cos(u), r * np.sin(u)
    dt = half_week(t - eph["toc"])
    clock = eph["af0"] + eph["af1"] * dt + eph["af2"] * dt * dt + F_REL * eph["e"] * eph["sqrta"] * np.sin(e)
    return np.array([x * np.cos(node) - y * np.cos(i) * np.sin(node), x * np.sin(node) + y * np.cos(i) * np.cos(node),
                     y * np.sin(i)]), clock - eph["tgd"]


# --- the way from a satellite to an antenna ---------------------------------


def geodetic(r: np.ndarray):
    p = np.hypot(r[0], r[1])
    lat = np.arctan2(r[2], p * (1 - WGS84_E2))
    h = 0.0
    for _ in range(6):
        n = WGS84_A / np.sqrt(1 - WGS84_E2 * np.sin(lat)**2)
        h = p * np.cos(lat) + r[2] * np.sin(lat) - WGS84_A**2 / n
        lat = np.arctan2(r[2], p * (1 - WGS84_E2 * n / (n + h)))
    return lat, np.arctan2(r[1], r[0]), h


def atmosphere(r: np.ndarray, sat: np.ndarray, tow, iono):
    """Tropospheric and ionospheric delay (m) between a satellite and an antenna at r, (3, ...) both."""
    lat, lon, h = geodetic(r)
    d = (sat - r) / np.linalg.norm(sat - r, axis=0)
    east = -np.sin(lon) * d[0] + np.cos(lon) * d[1]
    north = -np.sin(lat) * np.cos(lon) * d[0] - np.sin(lat) * np.sin(lon) * d[1] + np.cos(lat) * d[2]
    up = np.cos(lat) * np.cos(lon) * d[0] + np.cos(lat) * np.sin(lon) * d[1] + np.sin(lat) * d[2]
    up = np.clip(up, 0.02, 1.0)
    dry = np.where(h < 50e3, 2.47 * np.exp(-0.133e-3 * np.clip(h, -1e3, 50e3)) / (up + 0.0121), 0.0)
    el, az = np.arcsin(up) / PI, np.arctan2(east, north)
    alpha, beta = iono
    psi = 0.0137 / (el + 0.11) - 0.022
    phi = np.clip(lat / PI + psi * np.cos(az), -0.416, 0.416)
    lam = lon / PI + psi * np.sin(az) / np.cos(phi * PI)
    phi_m = phi + 0.064 * np.cos((lam - 1.617) * PI)
    local = (43200 * lam + tow) % 86400
    period = np.maximum(sum(b * phi_m**k for k, b in enumerate(beta)), 72000)
    amplitude = np.maximum(sum(a * phi_m**k for k, a in enumerate(alpha)), 0)
    x = 2 * PI * (local - 50400) / period
    vertical = 5e-9 + np.where(np.abs(x) < 1.57, amplitude * (1 - x**2 / 2 + x**4 / 24), 0)
    return dry, np.where(h < 100e3, C * (1 + 16 * (0.53 - el)**3) * vertical, 0.0)


def turned(s: np.ndarray, angle) -> np.ndarray:
    """Earth-fixed coordinates after the Earth has turned on by an angle."""
    return np.array([np.cos(angle) * s[0] + np.sin(angle) * s[1], np.cos(angle) * s[1] - np.sin(angle) * s[0], s[2]])


def way(eph: dict, r: np.ndarray, t, iono):
    """What a satellite's signal has behind it when it arrives at r (3, ...) at GPS time of week t.

    Returns c times (t - clock reading) for the code and for the carrier, which
    the ionosphere delays and advances, and the unit vector to the satellite.
    """
    flight = 0.075
    for _ in range(4):
        s, clock = satellite(eph, t - flight)
        sat = turned(s, OMEGA_E * flight)
        distance = np.linalg.norm(sat - r, axis=0)
        flight = distance / C
    dry, ion = atmosphere(r, sat, t, iono)
    # The delays make the signal leave earlier, but only by nanoseconds: the satellite is where it is.
    clocked = distance + dry - C * clock
    return clocked + ion, clocked - ion, (sat - r) / distance


# --- position ---------------------------------------------------------------


def stacked(ephemerides: dict, prns) -> dict:
    """The parameters of several satellites as arrays, for `way`."""
    prns = list(prns)
    return {k: np.array([ephemerides[p][k] for p in prns], float) for k in ephemerides[prns[0]]}


def fix(readings: dict, ephemerides: dict, iono, weights: dict):
    """Least-squares antenna position and time of week from satellite clock readings.

    Also returns what is left (m, weighted) and its derivatives by position and time.
    """
    prns = list(readings)
    eph = stacked(ephemerides, prns)
    first = readings[prns[0]]
    read = np.array([first + half_week(readings[p] - first) for p in prns])
    w = np.sqrt(np.array([min(weights[p], 600.0) for p in prns]) / 600.0 + 0.1)
    r, t = np.zeros(3), read.max() + 0.08
    for step in range(16):
        if step < 6:  # the position may still be inside the Earth: no atmosphere yet
            s, clock = satellite(eph, t - 0.075)
            flight = np.linalg.norm(s - r[:, None], axis=0) / C
            sat = turned(s, OMEGA_E * flight)
            distance = np.linalg.norm(sat - r[:, None], axis=0)
            path, u = distance - C * clock, (sat - r[:, None]) / distance
        else:
            path, _, u = way(eph, r[:, None], t, iono)
        misses = (C * (t - read) - path) * w
        rows = np.column_stack([-u.T, -np.ones(len(prns))]) * w[:, None]
        dx = np.linalg.lstsq(rows, misses, rcond=None)[0]
        r, t = r + dx[:3], t + dx[3] / C
        if step > 6 and np.linalg.norm(dx) < 1e-4:
            break
    return r, t, misses - rows @ dx, rows


def consistent(readings: dict, ephemerides: dict, iono, weights: dict, limit: float) -> tuple:
    """The fix that needs the fewest satellites left out for the rest to agree: position, time, satellites."""
    prns = list(readings)
    r, t, left, rows = fix(readings, ephemerides, iono, weights)
    best = np.inf, np.arange(len(prns))
    for out in range(max(1, min(4, len(prns) - 4))):
        # Every choice is a small linear problem around the fix with all satellites.
        keep = np.array(list(itertools.combinations(range(len(prns)), len(prns) - out)))
        a, b = rows[keep], left[keep][..., None]
        worst = np.abs(b - a @ (np.linalg.pinv(a) @ b)).max((1, 2))
        i = int(np.argmin(worst))
        best = min(best, (worst[i], keep[i]), key=lambda c: c[0])
        if best[0] < limit or out == 3:
            break
    chosen = [prns[i] for i in best[1]]
    r, t, *_ = fix({p: readings[p] for p in chosen}, ephemerides, iono, weights)
    return r, t, chosen


# --- one recording ----------------------------------------------------------


class Side:
    """What tracking found in one recording."""

    still = False  # nothing known about the motion of the antenna
    limit = 9.0  # m, how well the code measurements of good satellites agree

    def __init__(self, cap: Capture):
        self.cap = cap
        self.wrong: set[int] = set()  # satellites that did not agree with the others
        channels = track_all(cap)
        cuts = breaks(channels)
        found = []
        for c in channels:
            n = np.array([e[0] for e in c.log])
            edges = [0] + [int(np.searchsorted(n, cut)) for cut in cuts if n[0] < cut < n[-1]] + [n.size]
            for a, b in zip(edges[:-1], edges[1:]):
                # Leave out the bits around a cut, in which the loops settle again.
                a, b = a + 15 * (a > 0), b - 2 * (b < n.size)
                if b - a >= 60:
                    found.append(Stretch(c, a, b))
        self.stretches = [s for s in found if s.zero is not None]
        self._drop_ghosts()
        self.ephemerides, self.iono = self._message()

    def _drop_ghosts(self):
        """A strong satellite leaks through the codes of others. Such a ghost carries the strong one's message."""
        power: dict[int, float] = {}
        said: dict[int, set] = {}
        for s in self.stretches:
            power[s.prn] = max(power.get(s.prn, 0.0), s.power)
            said.setdefault(s.prn, set()).update(
                tuple(words) for _, number, words, *_ in s.subframes if number <= 3 and len(words) == 10 and None not in words)
        ghosts = {min(a, b, key=power.get) for a, b in itertools.combinations(said, 2) if said[a] & said[b]}
        self.stretches = [s for s in self.stretches if s.prn not in ghosts]

    def _message(self):
        """Ephemerides by satellite, and the ionospheric parameters if they were sent."""
        parts: dict[int, dict[tuple[int, int], tuple[int, list]]] = {}
        iono = None
        for s in self.stretches:
            for start, number, words, *_ in s.subframes:
                if len(words) < 10 or None in words:
                    continue
                if number <= 3:
                    issue = field(words, {1: 211, 2: 61, 3: 271}[number], 8)
                    parts.setdefault(s.prn, {})[number, issue] = (start, words)
                elif number == 4 and field(words, 63, 6) == 56:
                    scales = (2.0**-30, 2.0**-27, 2.0**-24, 2.0**-24, 2.0**11, 2.0**14, 2.0**16, 2.0**16)
                    v = [field(words, at, 8, True) * k for at, k in zip((69, 77, 91, 99, 107, 121, 129, 137), scales)]
                    iono = (tuple(v[:4]), tuple(v[4:]))
        ephemerides = {}
        for prn, have in parts.items():
            issues = [i for n, i in have if n == 1 and (2, i) in have and (3, i) in have]
            if issues:
                # after a changeover the latest complete data set
                newest = max(issues, key=lambda i: half_week(have[1, i][0] - next(iter(have.values()))[0]))
                eph = ephemeris(*(have[n, newest][1] for n in (1, 2, 3)))
                eph["sent"] = have[1, newest][0]
                ephemerides[prn] = eph
        return ephemerides, iono

    def readings(self, m: float, known) -> dict[int, tuple]:
        """prn -> (clock reading, carrier phase, power, whose whole number of cycles it is) at sample m."""
        best: dict[int, Stretch] = {}
        for s in self.stretches:
            if s.prn in known and s.covers(m) and (s.prn not in best or s.power > best[s.prn].power):
                best[s.prn] = s
        return {p: (*s.read(m), s.power, id(s)) for p, s in best.items()}

    def bits(self) -> dict[int, tuple[int, np.ndarray]]:
        """prn -> (number of the first bit since the start of the week, bits as +1 and -1, 0 where unknown)."""
        out = {}
        for prn in {s.prn for s in self.stretches}:
            mine = [s for s in self.stretches if s.prn == prn]
            starts = [round((s.zero + s.edge * 1e-3) / 0.02) for s in mine]
            first = min(starts)
            line = np.zeros(max(a + s.bits.size for a, s in zip(starts, mine)) - first, np.float32)
            for a, s in zip(starts, mine):
                for at, _, words, b, flip in s.subframes:
                    n = 30 * len(words)
                    line[a - first + b:a - first + b + n] = 1 - 2 * (s.bits[b:b + n] ^ flip)
            out[prn] = (first, line)
        return out


# --- an antenna that hears next to nothing ----------------------------------


class Indoor:
    """A recording whose satellites are too weak to be tracked, read with the help of the other one.

    The other recording tells which satellites there are, their orbits, the time
    to two seconds, roughly the place, and above all the message. With its bits
    taken out a satellite can be integrated coherently over the whole recording,
    and then stands 30 dB above the noise even at 15 dB-Hz. The antenna is taken
    to stand still.
    """

    still = True
    limit = 25.0
    SECONDS = 8  # of samples used to find the satellites
    BLOCK = 0.04  # seconds of one correlation in the final pass
    LAGS = 160  # quarter chips to either side

    def __init__(self, cap: Capture, helper: Side, ephemerides: dict, iono, place: np.ndarray, time: float):
        self.cap, self.ephemerides, self.iono = cap, ephemerides, iono
        self.wrong: set[int] = set()
        self.line = helper.bits()
        self.place = place  # first guess: where the other antenna is
        self.prns = [p for p in ephemerides if p in self.line]
        # GPS time of the sample taken u seconds (by the radio's clock) after the first one is
        # start + u + (rate u + drift u^2 / 2) / F_L1
        self.start, self.rate, self.drift = time, 0.0, 0.0
        found = self._find()
        self._align(found)
        self._integrate()

    def _time(self, u):
        return self.start + u + (self.rate * u + self.drift * u * u / 2) / F_L1

    def _doppler(self, prn: int, t: float) -> float:
        """Doppler shift (Hz) that the geometry gives a satellite."""
        a, b = (way(self.ephemerides[prn], self.place, t + h, self.iono)[1] for h in (-0.5, 0.5))
        return -(b - a) * F_L1 / C

    def _bit(self, prn: int, number: np.ndarray) -> np.ndarray:
        """The satellite's data bits by their number since the start of the week, 0 where unknown."""
        first, line = self.line[prn]
        i = half_week((np.asarray(number) - first) * 0.02) / 0.02
        i = np.rint(i).astype(int)
        return np.where((i >= 0) & (i < line.size), line[np.clip(i, 0, line.size - 1)], 0.0)

    def _find(self) -> list[tuple]:
        """(deviations above the noise, prn, Doppler, code delay) of the highest satellites, best first.

        10 ms coherently, 8 s in all. Every satellite shows the same offset of
        the oscillator, so they vote for it together.
        """
        cap, coherent = self.cap, 10
        n = int(round(cap.fs * 1e-3))
        limit = float(cap.meta["oscillator_tolerance_ppm"]) * 1e-6 * F_L1 + 100
        offsets = np.arange(-limit, limit + 25, 50.0)
        height = {p: way(self.ephemerides[p], self.place, self.start, self.iono)[2] @ self.place for p in self.prns}
        tops = sorted(self.prns, key=height.get, reverse=True)[:7]
        shifts = {p: self._doppler(p, self.start + self.SECONDS / 2) for p in tops}
        power = {p: np.zeros((offsets.size, Search.BINS)) for p in tops}
        samples, block = np.zeros(0, np.complex64), 0
        for second in range(self.SECONDS):
            while samples.size < 1000 * n:
                samples = np.concatenate([samples, cap.chunk(block, 20)])
                block += 20
            s = Search(cap, samples[:1000 * n], 1000)
            samples = samples[1000 * n:]
            ms = 1000 * second + np.arange(1000)
            for p in tops:
                last = None
                for j, offset in enumerate(offsets):
                    f = shifts[p] + offset
                    coarse = round(f / 500.0) * 500.0
                    if coarse != last:
                        half, last = coarse % 1000.0, coarse
                        k = int(round((coarse - half) * s.block_s))
                        slip = (ms * s.block_s * (1 + coarse / F_L1) - ms * 1e-3)[coherent // 2::coherent]
                        ramp = np.exp(-2j * np.pi * np.outer(slip, s.k / s.block_s)).astype(np.complex64)
                        y = (s.spectra[half][:, (s.k + k) % s.n] * s.replica[p]).reshape(slip.size, coherent, -1)
                        corr = np.fft.ifft(y * ramp[:, None], axis=2)
                    turn = np.exp(-2j * np.pi * ((cap.f_if + f) * ms * s.block_s % 1.0)).astype(np.complex64)
                    power[p][j] += np.sum(np.abs(np.einsum("bmd,bm->bd", corr, turn.reshape(-1, coherent)))**2, 0)
        z = {p: (v / np.median(v) - 1) * np.sqrt(self.SECONDS * 1000 / coherent) for p, v in power.items()}
        votes = sum(np.maximum(v.max(1) - 4.0, 0) for v in z.values())
        j = int(np.argmax(np.convolve(votes, [0.5, 1, 0.5], "same")))
        rows = np.arange(max(j - 1, 0), min(j + 2, offsets.size))
        found = []
        for p, v in z.items():
            i, d = np.unravel_index(np.argmax(v[rows]), v[rows].shape)
            found.append((float(v[rows[i], d]), p, shifts[p] + offsets[rows[i]], d / Search.BINS * 1e-3))
        return sorted(found, reverse=True)

    def _prompts(self, prn: int, doppler: float, rate: float, delay: float, seconds: float) -> np.ndarray:
        """One correlation per code period, from the first start of the code on; `doppler` holds at the first sample."""
        cap = self.cap
        out = []
        for second in range(int(seconds)):
            periods = 1000 * second + np.arange(1001)
            u = periods * 1e-3 + delay
            starts = (u - (doppler * (u - delay) + rate * u * u / 2) / F_L1) * cap.fs
            a, b = int(np.ceil(starts[0])), int(np.ceil(starts[-1]))
            if b >= cap.samples:
                break
            k0, k1 = a // cap.BLOCK, -(-b // cap.BLOCK)
            x = cap.chunk(k0, k1 - k0)[a - k0 * cap.BLOCK:b - k0 * cap.BLOCK]
            u = np.arange(a, b) / cap.fs
            cycles = (cap.f_if * u) % 1.0 + doppler * u + rate * u * u / 2
            chips = (u - delay + (doppler * (u - delay) + rate * u * u / 2) / F_L1) * CHIP_RATE
            whole = np.floor(chips).astype(np.int64)
            y = x * WIPE[(cycles * TABLE).astype(np.int64) & (TABLE - 1)] * CODES[prn][whole % 1023]
            out.append(np.add.reduceat(y, np.searchsorted(whole, 1023 * periods[:-1])))
        return np.concatenate(out)

    def _align(self, found: list[tuple]):
        """The time of the first sample, by finding the other recording's bits in the strongest satellites."""
        half = self.SECONDS / 2
        support = []
        for _, p, doppler, delay in found[:3]:
            prompts = self._prompts(p, doppler, 0.0, delay, self.SECONDS)
            ms = np.arange(prompts.size) * 1e-3
            best = (0.0,)
            for rate in np.arange(-12.0, 12.1, 1.0):
                turned = prompts * np.exp(-1j * np.pi * rate * (ms - half)**2)
                energy = np.sum(np.abs(np.fft.fft(turned.reshape(-1, 10), 200, axis=1))**2, 0)  # 5 Hz steps
                i = max(range(-15, 16), key=lambda i: energy[i])
                best = max(best, (energy[i], rate, 5.0 * i))
            _, rate, extra = best
            turned = prompts * np.exp(-2j * np.pi * (extra * ms + rate * (ms - half)**2 / 2))
            total = np.concatenate([[0], np.cumsum(turned)])
            # A code period starts at every whole millisecond of the satellite's clock. Which one started at `delay`?
            travel = way(self.ephemerides[p], self.place, self.start, self.iono)[0] / C
            guess = int(round((self.start + delay - travel) * 1000))
            tried = np.arange(guess - 2200, guess + 2201)
            scores = np.zeros(tried.size)
            for i, ms0 in enumerate(tried):
                edge = -ms0 % 20
                sums = np.diff(total[edge::20])
                wiped = sums * self._bit(p, (ms0 + edge) // 20 + np.arange(sums.size))
                wiped = wiped[:wiped.size // 25 * 25].reshape(-1, 25)
                scores[i] = np.sum(np.max(np.abs(np.fft.fft(wiped, 64, axis=1))**2, 1))
            begin = tried * 1e-3 - delay
            begin += np.array([way(self.ephemerides[p], self.place, self.start + d, self.iono)[0] / C
                               for d in (-2.2, 2.2)]) @ np.array([np.linspace(1, 0, tried.size), np.linspace(0, 1, tried.size)])
            support.append((scores / np.median(scores) - 1, begin, p, doppler + extra, rate, delay))
        # The satellites agree on the time to the few microseconds that the distance between the antennas is worth.
        best = None
        for scores, begin, *_ in support:
            for i in np.argsort(scores)[-20:]:
                votes = [(s[np.argmin(np.abs(b - begin[i]))], k) for k, (s, b, *_) in enumerate(support)]
                if best is None or sum(v for v, _ in votes) > best[0]:
                    best = (sum(v for v, _ in votes), begin[i], max(votes)[1])
        _, self.start, k = best
        _, begin, p, doppler, rate, delay = support[k]
        self.start = float(begin[np.argmin(np.abs(begin - self.start))])
        shape = [self._doppler(p, self.start + u) for u in (0.0, 2 * half)]
        self.drift = rate - (shape[1] - shape[0]) / (2 * half)
        self.rate = doppler - half * rate - shape[0]
        self._follow(p, doppler - half * rate, rate, delay)

    def _follow(self, prn: int, doppler: float, rate: float, delay: float):
        """Extends the oscillator's frequency to the whole recording along one satellite, second by second."""
        prompts = self._prompts(prn, doppler, rate, delay, self.cap.samples / self.cap.fs)
        travel = way(self.ephemerides[prn], self.place, self.start, self.iono)[0] / C
        ms0 = int(round((self.start + delay - travel) * 1000))
        edge = -ms0 % 20
        ms = np.arange(prompts.size)
        wiped = prompts * self._bit(prn, (ms0 + ms) // 20)
        wiped = wiped[edge:edge + (ms.size - edge) // 500 * 500]
        when, extra = [], []
        fit = np.zeros(2)
        for i in range(wiped.size // 500):  # half seconds
            t = (edge + 500 * i + np.arange(500)) * 1e-3
            turned = wiped[500 * i:500 * i + 500] * np.exp(-2j * np.pi * (fit[1] * t + fit[0] * t * t / 2))
            if not turned.any():
                continue
            line = np.abs(np.fft.fft(turned.reshape(25, 20).sum(1), 512))**2
            j = int(np.argmax(line))
            df = (j if j < 256 else j - 512) * 50.0 / 512
            when.append(t.mean())
            extra.append(fit[1] + fit[0] * t.mean() + df)
            if len(when) >= 6:
                w = np.array(when)
                e = np.array(extra)
                fit = np.polyfit(w, e, 1)
                for _ in range(3):  # without the seconds in which noise won
                    good = np.abs(e - np.polyval(fit, w)) < 3.0
                    if good.sum() >= 4:
                        fit = np.polyfit(w[good], e[good], 1)
        self.drift += fit[0]
        self.rate += fit[1]

    def _correlate(self) -> dict[int, np.ndarray]:
        """prn -> correlations (blocks, lags) with everything known taken out: carrier, code, bits.

        The samples of a block are folded into the quarter chips of one code
        period first, which makes all lags as cheap as one.
        """
        cap, fs = self.cap, self.cap.fs
        part = int(round(0.02 * fs))
        per = int(round(self.BLOCK / 0.02))
        parts = cap.samples // part // per * per
        u = np.arange(2 * parts + 1) * (part / 2) / fs
        t = self._time(u)
        k = np.arange(part, dtype=float)
        paths, out, spectra = {}, {}, {}
        place = np.repeat(self.place[:, None], t.size, 1)
        for p in self.prns:
            code, carrier, _ = way(self.ephemerides[p], place, t, self.iono)
            clock = t - code / C
            paths[p] = (_quadratic((clock - np.floor(clock[0])) * CHIP_RATE, part),
                        _quadratic(self.rate * u + self.drift * u * u / 2 - carrier * (F_L1 / C), part), clock[::2] / 0.02)
            out[p] = np.zeros((parts // per, 2 * self.LAGS + 1), np.complex64)
            spectra[p] = np.conj(np.fft.fft(np.repeat(CODES[p], 4)))
        folded = {p: np.zeros((2, 4092)) for p in self.prns}
        back = -np.arange(-self.LAGS, self.LAGS + 1) % 4092
        x, x0, block = np.zeros(0, np.complex64), 0, 0
        for i in range(parts):
            a = i * part
            if a + part > x0 + x.size:
                x, x0 = np.concatenate([x[a - x0:], cap.chunk(block, 40)]), a
                block += 40
            now = x[a - x0:a - x0 + part]
            base = (a * cap.f_if / fs) % 1.0
            for p in self.prns:
                chips, cycles, bit = paths[p]
                turn = base + cycles[0][i] % 1.0 + k * (cycles[1][i] + cap.f_if / fs + k * cycles[2][i])
                chip = chips[0][i] + k * (chips[1][i] + k * chips[2][i])
                number = int(np.floor(bit[i]))
                here, then = self._bit(p, np.array([number, number + 1]))
                change = int(np.clip(np.ceil((number + 1 - bit[i]) * 0.02 * fs), 0, part))
                sign = np.full(part, then, np.float32)
                sign[:change] = here
                y = now * WIPE[(turn * TABLE).astype(np.int64) & (TABLE - 1)] * sign
                bins = (chip * 4).astype(np.int64) % 4092
                folded[p][0] += np.bincount(bins, y.real, 4092)
                folded[p][1] += np.bincount(bins, y.imag, 4092)
                if i % per == per - 1:
                    # correlation at lag n: the signal is n quarter chips further than it was taken for
                    line = np.fft.ifft(np.fft.fft(folded[p][0] + 1j * folded[p][1]) * spectra[p])
                    out[p][i // per] = line[back]
                    folded[p][:] = 0
        self.when = (np.arange(parts // per) + 0.5) * per * part / fs
        return out

    def _integrate(self):
        """Code delay and carrier phase of every satellite that can be heard, from the whole recording."""
        blocks = self._correlate()
        t = self.when
        middle = t.mean()
        size = 4096
        self.heard: dict[int, tuple] = {}
        turns = {}
        rates = np.arange(-1.0, 1.0, 0.0004)
        for p, c in blocks.items():
            power = np.sum(np.abs(c)**2, 0)
            lag = int(np.argmax(power))
            z = (power[lag] / np.median(power) - 1) * np.sqrt(t.size)
            if z < 6 or not 2 <= lag <= 2 * self.LAGS - 2:
                continue
            best = (0.0,)
            for part in np.array_split(rates, 25):
                turned = c[:, lag] * np.exp(-1j * np.pi * np.outer(part, (t - middle)**2))
                line = np.abs(np.fft.fft(turned, size, axis=1))
                i, j = np.unravel_index(np.argmax(line), line.shape)
                best = max(best, (float(line[i, j]), float(part[i]), (j if j < size // 2 else j - size) / size / self.BLOCK))
            turns[p] = best
        # The oscillator's part of the remaining frequency and drift is common; geometry leaves little to choose.
        common = np.median([r for _, r, _ in turns.values()])
        for p, (_, rate, f) in turns.items():
            if abs(rate - common) > 0.05:
                continue
            c = blocks[p]
            power = np.abs(np.exp(-2j * np.pi * (f * t + rate * (t - middle)**2 / 2)) @ c)
            lag = int(np.argmax(power))
            if not 2 <= lag <= 2 * self.LAGS - 2:
                continue
            still = np.exp(-2j * np.pi * (f * t + rate * (t - middle)**2 / 2)) * c[:, lag]
            total = still.sum()
            noise = np.median(power)**2 / np.log(2)
            strength = float(abs(total)**2 / noise)
            if strength < 40:
                continue
            early, late = power[lag - 1], power[lag + 1]
            # what is left of the phase: a parabola through eight parts of the recording
            pieces = np.array([(s.sum(), w.mean()) for s, w in zip(np.array_split(still, 8), np.array_split(t, 8))])
            left = np.angle(pieces[:, 0] * np.conj(total)) / (2 * np.pi)
            bend = np.polyfit(pieces[:, 1].real - middle, left, 2, w=np.abs(pieces[:, 0]))
            chips = (lag - self.LAGS) / 4 + 0.75 * (late - early) / (late + early)
            self.heard[p] = (chips / CHIP_RATE, float(np.angle(total) / (2 * np.pi)), f, rate, bend, strength)
        self.middle = middle

    def readings(self, m: float, known) -> dict[int, tuple]:
        """prn -> (clock reading, carrier phase, power, whose whole number of cycles it is) at sample m."""
        u = m / self.cap.fs
        t = self._time(u)
        out = {}
        for p, (late, phase, f, rate, bend, strength) in self.heard.items():
            if p in known:
                code, carrier, _ = way(self.ephemerides[p], self.place, t, self.iono)
                h = u - self.middle
                rest = phase + f * u + rate * h * h / 2 + np.polyval(bend, h)
                out[p] = (t - code / C + late, self.rate * u + self.drift * u * u / 2 - carrier * (F_L1 / C) + rest,
                          strength / 25, p)
        return out


def _quadratic(y: np.ndarray, part: int) -> tuple:
    """Per-sample coefficients of the parabola through the start, middle and end of each part."""
    a, b, c = y[:-1:2], y[1::2], y[2::2]
    return a, (4 * b - 3 * a - c) / part, 2 * (a - 2 * b + c) / part**2


# --- the vector between the antennas ----------------------------------------


class Pair:
    """Both recordings on one clock: fixes, and phase differences that only the geometry explains."""

    def __init__(self, folder: Path):
        self.a = Side(Capture(folder, "a"))
        b = Side(Capture(folder, "b"))
        self.ephemerides = {p: e for p, e in {**b.ephemerides, **self.a.ephemerides}.items() if e["health"] == 0}
        self.iono = self.a.iono or b.iono or ((0.0,) * 4, (0.0,) * 4)
        if len({s.prn for s in b.stretches} & set(self.ephemerides)) < 5:
            middle = self.a.cap.samples / 2
            r, t, *_ = self.locate(self.a, middle)
            b = Indoor(b.cap, self.a, self.ephemerides, self.iono, r, t - middle / self.a.cap.fs)
        self.b = b
        self.times = []  # (sample of B, its GPS time), once a second
        for m in np.arange(0.5, b.cap.samples / b.cap.fs, 1.0) * b.cap.fs:
            here = self.locate(b, m)
            if here:
                self.times.append((m, here[1]))

    def locate(self, side, m: float):
        """Position, time of week and readings of the satellites that agree, at sample m; None without a fix."""
        read = side.readings(m, self.ephemerides)
        if len(read) < 5:
            return None
        clocks, weights = {p: v[0] for p, v in read.items()}, {p: v[2] for p, v in read.items()}
        chosen, left = [p for p in read if p not in side.wrong], np.inf
        if len(chosen) >= 5:
            r, t, left, _ = fix({p: clocks[p] for p in chosen}, self.ephemerides, self.iono, weights)
        if np.max(np.abs(left)) > side.limit:
            r, t, chosen = consistent(clocks, self.ephemerides, self.iono, weights, side.limit)
            side.wrong |= set(read) - set(chosen)
        return r, t, {p: read[p] for p in chosen}

    def together(self, m: float):
        """Fixes of both antennas at the instant of sample m of A."""
        a = self.locate(self.a, m)
        if a is None or not self.times:
            return None
        # the sample of B taken at that time: from the nearest second with a fix, then once more from there
        near, known = min(self.times, key=lambda q: abs(half_week(q[1] - a[1])))
        guess = near + half_week(a[1] - known) * self.b.cap.fs
        for _ in range(3):
            b = self.locate(self.b, guess)
            if b is None:
                return None
            miss = half_week(a[1] - b[1]) * self.b.cap.fs
            if abs(miss) < 0.01:
                return a, b
            guess += miss
        return a, b

    def differences(self, a, b, prns):
        """Phase of B minus phase of A without what the fixes explain (cycles), and directions / wavelength."""
        eph = stacked(self.ephemerides, prns)
        _, way_a, _ = way(eph, a[0][:, None], a[1], self.iono)
        _, way_b, u = way(eph, b[0][:, None], b[1], self.iono)
        phase = np.array([b[2][p][1] - a[2][p][1] for p in prns])
        return phase + (way_b - way_a) * F_L1 / C, u.T * F_L1 / C

    def baseline(self, m: float):
        """Fix of A at sample m, and the vector from A to B to a few millimetres."""
        a, b = self.together(m)
        prns = [p for p in a[2] if p in b[2]]
        # The same whole numbers hold as long as the same loops ran. Other moments nearby help to find them.
        moments = [(a, b)]
        for k in range(-50, 51, 2) if self.b.still else range(-20, 21):
            other = k and self.together(m + k * self.a.cap.fs)
            if other and all(other[i][2].get(p, (0,) * 4)[3] == here[2][p][3] for i, here in enumerate((a, b)) for p in prns):
                moments.append(other)
        if self.b.still:  # one place for each antenna at all moments
            place_a = np.mean([u[0] for u, _ in moments], 0)
            moments = [((place_a, *u[1:]), (b[0], *v[1:])) for u, v in moments]
        y, g = map(np.array, zip(*(self.differences(u, v, prns) for u, v in moments)))
        w = np.sqrt([min(a[2][p][2], b[2][p][2], 600.0) for p in prns])
        w = w / w.max()
        centre, reach = drift_of_phases(y, g, w) if self.b.still else (np.zeros(3), 5.0)
        whole = whole_cycles(y, g, w, centre, reach, self.b.still)
        # A few metres of height already matter to the troposphere, so the vector is found in two steps.
        used, place_b = moments if self.b.still else moments[:1], b[0]
        for _ in range(2):
            y, g = map(np.array, zip(*(self.differences(u, (place_b, *v[1:]), prns) for u, v in used)))
            place_b = place_b + shift_from(y - whole, g, w)
        return a, place_b - used[0][0][0]


def shift_from(y: np.ndarray, g: np.ndarray, w: np.ndarray) -> np.ndarray:
    """Least squares for y = g @ shift + a number per moment; y and g are for (moments, satellites)."""
    share = w**2 / np.sum(w**2)
    left = (y - (y @ share)[:, None]) * w
    turn = (g - np.einsum("kns,n->ks", g, share)[:, None]) * w[None, :, None]
    return np.linalg.lstsq(turn.reshape(-1, 3), left.reshape(-1), rcond=None)[0]


def drift_of_phases(y: np.ndarray, g: np.ndarray, w: np.ndarray) -> tuple[np.ndarray, float]:
    """Shift of a standing antenna from the way its phase differences change with time, and how far off that may be.

    y = g @ shift + a number per satellite + a number per moment. While the
    satellites move, g turns by about 0.2 radians in 1000 seconds, which is
    little, but the phases are good to a millimetre.
    """
    k, n = y.shape
    a = np.zeros((k * n, 3 + k + n))
    a[:, :3] = g.reshape(-1, 3)
    a[np.arange(k * n), 3 + np.repeat(np.arange(k), n)] = 1
    a[np.arange(k * n), 3 + k + np.tile(np.arange(n), k)] = 1
    weight = np.tile(w, k)
    inverse = np.linalg.pinv(a * weight[:, None], rcond=1e-9)
    # neighbouring moments share the noise of the same parabola, so count only a few of them as independent
    spread = 0.02 * np.sqrt(np.trace(inverse[:3] @ inverse[:3].T) * max(1, k / 4))
    return inverse[:3] @ (y.reshape(-1) * weight), float(np.clip(5 * spread, 1.0, 12.0))


def whole_cycles(y: np.ndarray, g: np.ndarray, w: np.ndarray, centre: np.ndarray, reach: float, still: bool) -> np.ndarray:
    """The whole number in the phase differences y (moments, satellites) of every satellite, relative to one of them.

    y = g @ shift + whole number of the satellite + something common to the
    moment. A shift has three unknowns, so whole numbers for three satellites,
    relative to a fourth, make a candidate; the other satellites, and the same
    satellites at other moments, then have to come out whole as well. Every
    candidate within `reach` metres of `centre` is tried. An antenna that
    stands still has the same shift at all moments.
    """
    k, n = y.shape
    ref = int(np.argmax(w))
    others = [i for i in range(n) if i != ref]
    slope = (g[0] - g[0, ref])[others]
    value = (y[0] - y[0, ref])[others] - slope @ centre
    three = list(max(itertools.combinations(range(n - 1), 3),
                     key=lambda c: abs(np.linalg.det(slope[list(c)])) * min(w[others][list(c)])))
    spans = [reach * np.linalg.norm(slope[c]) for c in three]
    grids = [np.arange(np.ceil(value[c] - s), np.floor(value[c] + s) + 1) for c, s in zip(three, spans)]
    whole = np.stack(np.meshgrid(*grids, indexing="ij"), -1).reshape(-1, 3)
    shift = (value[three] - whole) @ np.linalg.inv(slope[three]).T
    shift = shift[np.linalg.norm(shift, axis=1) < reach]
    rest = value - shift @ slope.T
    near = np.rint(rest)
    cost = np.sum(((rest - near) * w[others])**2, 1)
    numbers = np.unique(near[np.argsort(cost)[:500]], axis=0)
    full = np.zeros((len(numbers), n))
    full[:, others] = numbers

    # Judge the best of them by all moments, without the common part of each.
    share = w**2 / np.sum(w**2)
    left = y - (y @ share)[:, None]
    turn = (g - np.einsum("kns,n->ks", g, share)[:, None]) * w[None, :, None]
    right = (left[None] - (full - (full @ share)[:, None])[:, None]) * w  # (candidates, moments, satellites)
    groups = [slice(None)] if still else [slice(i, i + 1) for i in range(k)]  # of moments with one shift
    misfit = np.zeros(len(full))
    for i in groups:
        a, b = turn[i].reshape(-1, 3), right[:, i].reshape(len(full), -1)
        misfit += np.sum((b - b @ np.linalg.pinv(a).T @ a.T)**2, 1)
    return full[np.argmin(misfit)]


def full_week(ephemerides: dict, date: str) -> tuple[int, float]:
    """The full GPS week number, resolved with the recording date, and a time of week that belongs to it."""
    about = (datetime.date.fromisoformat(date) - datetime.date(1980, 1, 6)).days / 7
    votes = [(e["week"], e["sent"]) for e in ephemerides.values()]
    week, sent = max(votes, key=votes.count)
    return week + 1024 * round((about - week) / 1024), float(sent)


def solve(folder: Path) -> dict:
    pair = Pair(folder)
    week, reference = full_week(pair.ephemerides, pair.a.cap.meta["date"])
    fixes = []
    for m in pair.a.cap.meta["epochs"]:
        (r, t, _), vector = pair.baseline(m)
        absolute = week * WEEK + reference + half_week(t - reference)
        fixes.append({"sample": m, "gps_week": int(absolute // WEEK), "gps_tow": t % WEEK,
                      "position_a_m": r.tolist(), "baseline_m": vector.tolist()})
    return {"fixes": fixes}


if __name__ == "__main__":
    Path(sys.argv[2]).write_text(json.dumps(solve(Path(sys.argv[1])), indent=2) + "\n")
