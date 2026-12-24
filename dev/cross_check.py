"""Measures simulated baselines with GNSS-SDR and RTKLIB, two independent open-source programs.

    python dev/cross_check.py [--as-is] [CASE ...]      # default: the cases checked in CI

The simulator defines what is right in this task, to a centimetre, so agreement
with the reference solution, which has the same author, is not enough. GNSS-SDR
turns each recording into RINEX observations with its own tracking loops and
its own message decoder; RTKLIB resolves the whole cycles and computes the
vector between the antennas with its own models, for every second by itself.
What they find is compared with where the antennas were put.

Differences to the graded cases:

- GNSS-SDR needs up to 30 s to collect the ephemerides, so the recordings go on
  for 100 s, without tunnels, lost samples and hidden satellites.
- RTKLIB takes the ionosphere to be the same at nearby antennas, so it is night.
  With --as-is the ionosphere of the case is kept, and the vector comes out a few
  millionths too short, as is known of measurements that neglect it.
- RTKLIB has another model of the troposphere, which matters if one antenna is far
  above the other: c02_valley_and_summit cannot be checked in this way.
- Antenna A has to stand still.

GNSS-SDR works in threads, so no two runs are quite the same. Now and then it finds
a satellite late, and RTKLIB is then certain of the whole cycles in few seconds only.
Such a run says nothing about the vector and is repeated, twice at most.

Recordings are converted to complex 8-bit samples around 0 Hz first, which every
GNSS-SDR build reads. Needs the packages gnss-sdr and rtklib (Ubuntu 24.04:
apt install gnss-sdr rtklib).
"""

from __future__ import annotations

import datetime
import subprocess
import sys
import tempfile
from dataclasses import replace
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "tests"), str(ROOT / "environment" / "build")]
from make_examples import EXAMPLES  # noqa: E402
from scenarios import HIDDEN  # noqa: E402
from sim import capture  # noqa: E402

DEFAULT = ["c01_rooftop", "c03_equatorial_noon", "c09_changeover"]
ALLOWED = 0.01  # m, median error

CONFIG = """[GNSS-SDR]
GNSS-SDR.internal_fs_sps={fs}
SignalSource.implementation=File_Signal_Source
SignalSource.filename={folder}/baseband.bin
SignalSource.item_type=ibyte
SignalSource.sampling_frequency={fs}
SignalSource.repeat=false
SignalConditioner.implementation=Signal_Conditioner
DataTypeAdapter.implementation=Ibyte_To_Complex
InputFilter.implementation=Pass_Through
InputFilter.item_type=gr_complex
Resampler.implementation=Pass_Through
Resampler.item_type=gr_complex
Channels_1C.count={channels}
Channels.in_acquisition=4
Channel.signal=1C
Acquisition_1C.implementation=GPS_L1_CA_PCPS_Acquisition
Acquisition_1C.item_type=gr_complex
Acquisition_1C.coherent_integration_time_ms=1
Acquisition_1C.pfa=0.01
Acquisition_1C.doppler_max={doppler}
Acquisition_1C.doppler_step=250
Acquisition_1C.max_dwells=20
Tracking_1C.implementation=GPS_L1_CA_DLL_PLL_Tracking
Tracking_1C.item_type=gr_complex
Tracking_1C.pll_bw_hz=25.0
Tracking_1C.dll_bw_hz=1.0
Tracking_1C.early_late_space_chips=0.5
TelemetryDecoder_1C.implementation=GPS_L1_CA_Telemetry_Decoder
Observables.implementation=Hybrid_Observables
PVT.implementation=RTKLIB_PVT
PVT.positioning_mode=Single
PVT.output_rate_ms=200
PVT.display_rate_ms=1000
PVT.iono_model=Broadcast
PVT.trop_model=Saastamoinen
PVT.output_enabled=true
PVT.output_path={folder}
PVT.rinex_output_enabled=true
PVT.rinex_output_path={folder}
PVT.rinex_version=3
PVT.rinexobs_rate_ms=1000
PVT.nmea_output_file_enabled=false
PVT.gpx_output_enabled=false
PVT.geojson_output_enabled=false
PVT.kml_output_enabled=false
PVT.xml_output_enabled=false
PVT.rtcm_output_file_enabled=false
"""


def to_baseband(rec, which: str, folder: Path) -> int:
    """Rewrites a recording as interleaved signed bytes around 0 Hz; returns the sampling rate."""
    radio, block = rec.radio, 1 << 20
    raw = np.memmap(folder / f"{which}.bin", np.uint8, "r")
    total = int(round(rec.duration * radio.sample_rate))
    with open(folder / "baseband.bin", "wb") as f:
        for a in range(0, total, block):
            b = min(a + block, total)
            if radio.sample_format in ("ci8", "cu8"):
                part = np.asarray(raw[2 * a:2 * b])
                out = part.view(np.int8) if radio.sample_format == "ci8" else (part.astype(int) - 128).astype(np.int8)
            elif radio.sample_format == "ci2":
                c = np.asarray(raw[a // 2:b // 2])
                out = np.array([20, 60, -20, -60], np.int8)[np.stack([c >> 6, c >> 4 & 3, c >> 2 & 3, c & 3], 1).ravel()]
            else:
                x = np.unpackbits(raw[a // 8:(b + 7) // 8])[:b - a] * 2.0 - 1
                phase = (np.arange(a, b) * (radio.intermediate_frequency / radio.sample_rate)) % 1.0
                iq = 60 * x * np.exp(-2j * np.pi * phase)
                out = np.rint(np.stack([iq.real, iq.imag], 1).ravel()).astype(np.int8)
            out.tofile(f)
    return int(round(radio.sample_rate))


def observe(case, which: str, folder: Path) -> tuple[Path, Path]:
    """RINEX observation and navigation files of one recording."""
    folder.mkdir()
    rec = getattr(case, which)
    capture.record(case, which, folder)
    fs = to_baseband(rec, which, folder)
    view = capture.in_view(case, rec, capture.broadcast(case))
    doppler = int(6e3 + rec.radio.tolerance_ppm * 1575)
    (folder / "receiver.conf").write_text(CONFIG.format(fs=fs, folder=folder, doppler=doppler, channels=len(view)))
    subprocess.run(["gnss-sdr", f"--config_file={folder}/receiver.conf", f"--log_dir={folder}"], cwd=folder,
                   capture_output=True, timeout=1800)
    (folder / "baseband.bin").unlink()
    # by the RINEX names, .26O and .26N: gnss-sdr.INFO, its log, ends with an O as well
    return next(folder.glob("*.[0-9][0-9]O")), next(folder.glob("*.[0-9][0-9]N"))


def measure(case, as_is: bool) -> tuple[float, str]:
    """Median error (m) of the vector from A to B by GNSS-SDR and RTKLIB, and a line about it."""
    with tempfile.TemporaryDirectory(prefix="gnss_") as tmp:
        long = replace(case, a=replace(case.a, duration=100.0, lost=(), outages=()),
                       b=replace(case.b, duration=100.0, lost=(), outages=(), received=()), epochs=(50.0,),
                       iono=case.iono if as_is else capture.QUIET_IONO)
        base, nav = observe(long, "a", Path(tmp) / "a")
        rover, _ = observe(long, "b", Path(tmp) / "b")
        place = long.a.path.at(0.0)[0][:, 0]
        out = Path(tmp) / "solution.pos"
        subprocess.run(["rnx2rtkp", "-p", "2", "-f", "1", "-m", "5", "-v", "3", "-e", "-t", "-d", "6", "-o", str(out),
                        "-r", *(f"{x:.4f}" for x in place), str(rover), str(base), str(nav)],
                       capture_output=True, check=True, timeout=600)
        rows = [line.split() for line in out.read_text().splitlines() if line and line[0] != "%"]
        first = datetime.datetime(1980, 1, 6) + datetime.timedelta(seconds=case.week * capture.WEEK + case.tow)
        errors, stretch = [], []
        for row in rows:
            if row[5] != "1":  # RTKLIB is not certain of the whole cycles
                continue
            t = (datetime.datetime.strptime(" ".join(row[:2]), "%Y/%m/%d %H:%M:%S.%f") - first).total_seconds()
            want = long.b.path.at(t)[0][:, 0] - place
            got = np.array([float(x) for x in row[2:5]]) - place
            errors.append(np.linalg.norm(got - want))
            stretch.append((got - want) @ want / (want @ want))
        if not errors or 2 * len(errors) < len(rows):
            return np.inf, f"whole cycles in only {len(errors)} of {len(rows)} seconds"
        middle, length = float(np.median(errors)), float(np.linalg.norm(want))
        ppm = f", length {np.median(stretch) * 1e6:+.2f} ppm off" if length > 1000 else ""
        return middle, (f"{length:8.1f} m apart, whole cycles in {len(errors)} of {len(rows)} seconds, "
                        f"median error {middle * 1000:.1f} mm{ppm}")


def main() -> int:
    as_is = "--as-is" in sys.argv
    wanted = [a for a in sys.argv[1:] if a != "--as-is"] or DEFAULT
    problems = 0
    for case in HIDDEN + EXAMPLES:
        if case.name in wanted:
            for _ in range(3):
                error, line = measure(case, as_is)
                print(f"{case.name:22s} {line}", flush=True)
                if as_is or np.isfinite(error):
                    break
            problems += error > ALLOWED
    return 1 if problems and not as_is else 0


if __name__ == "__main__":
    sys.exit(main())
