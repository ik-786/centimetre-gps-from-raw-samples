"""Draws the figures of the README from hidden cases and the reference solution.

    python dev/accuracy.py --noises 2 --save docs/accuracy.json
    python dev/make_figures.py [overview] [silent_loss] [indoors]

Needs matplotlib. Simulates three cases and runs the reference on them, which
takes about ten minutes.
"""

from __future__ import annotations

import json
import sys
import tempfile
from pathlib import Path

import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "tests"), str(ROOT / "solution")]
import baseline  # noqa: E402
from check import BASELINE_M  # noqa: E402
from scenarios import HIDDEN  # noqa: E402
from sim.capture import simulate  # noqa: E402

BLUE, ORANGE, INK, MUTED, GRID = "#2a78d6", "#d9480f", "#1f2328", "#57606a", "#e6e8eb"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": "#afb8c1", "axes.labelcolor": MUTED,
    "axes.titlesize": 10, "axes.titleweight": "bold", "axes.titlecolor": INK, "axes.titlelocation": "left",
    "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False,
    "axes.linewidth": 0.8, "svg.hashsalt": "gps", "figure.facecolor": "white"})


def make(name: str, folder: str) -> tuple[Path, dict]:
    return Path(folder), simulate(next(c for c in HIDDEN if c.name == name), Path(folder))


def save(fig, name: str):
    fig.savefig(ROOT / "docs" / f"{name}.svg", metadata={"Date": None, "Creator": None})
    print(f"docs/{name}.svg", flush=True)


def candidates(pair, m: float):
    """Every shift of B within 1.5 m that fits four satellites exactly: distance from the best one (m), misfit (cycles)."""
    a, b = pair.together(m)
    prns = [p for p in a[2] if p in b[2]]
    y, g = pair.differences(a, b, prns)
    slope, value = g[1:] - g[0], y[1:] - y[0]
    spans = [np.arange(np.ceil(v - s), np.floor(v + s) + 1) for v, s in zip(value[:3], 3.0 * np.linalg.norm(slope[:3], axis=1))]
    whole = np.stack(np.meshgrid(*spans, indexing="ij"), -1).reshape(-1, 3)
    shift = (value[:3] - whole) @ np.linalg.inv(slope[:3]).T
    rest = value - shift @ slope.T
    misfit = np.sqrt(np.mean((rest - np.rint(rest))[:, 3:]**2, 1))
    distance = np.linalg.norm(shift - shift[np.argmin(misfit)], axis=1)
    near = distance < 1.5
    return distance[near], misfit[near], len(prns)


def overview():
    fig, axes = plt.subplots(2, 2, figsize=(11, 6.4))
    with tempfile.TemporaryDirectory() as tmp:
        folder, truth = make("c01_rooftop", tmp)
        caps = [baseline.Capture(folder, k) for k in "ab"]

        ax = axes[0, 0]
        for k, (cap, at) in enumerate(zip(caps, (45, -45))):
            n = int(88e-6 * cap.fs)
            ax.plot(np.arange(n) / cap.fs * 1e6, cap._decode(0, n).real / 1.6 + at, color=BLUE, lw=0.9)
            ax.text(91, at, "AB"[k], color=INK, weight="bold", va="center")
        ax.set(title="1  What the agent gets: two files of samples that look like noise", xlabel="time (µs)", yticks=[],
               xlim=(0, 95))
        ax.spines["left"].set_visible(False)

        cap = caps[0]
        x = cap.chunk(0, 40)
        search = baseline.Search(cap, x, 20)
        found = search.best(range(1, 33), 0.0, 6e3)
        prn = max(found, key=lambda p: found[p][0])
        _, doppler, delay = found[prn]
        half = doppler % 1000.0
        shift = int(round((doppler - half) / 1000.0 * search.block_s * 1000))
        y = search.spectra[half][:, (search.k + shift) % search.n] * search.replica[prn]
        power = np.sum(np.abs(np.fft.ifft(y, axis=1))**2, 0)
        power /= np.median(power)
        chips = np.arange(power.size) / power.size * 1023
        ax = axes[0, 1]
        ax.plot(chips, power, color=BLUE, lw=0.9)
        j = int(np.argmax(power))
        side = dict(ha="left") if chips[j] < 600 else dict(ha="right")
        ax.text(chips[j] + (25 if chips[j] < 600 else -25), power[j] * 0.93, f"PRN {prn}: {chips[j]:.0f} chips, {doppler:+.0f} Hz",
                color=INK, **side)
        ax.set(title="2  One satellite, once its code is taken out", xlabel="code delay (chips)", ylabel="power / noise",
               xlim=(0, 1023), ylim=(0, None))
        ax.grid(axis="y", color=GRID, lw=0.8)

        pair = baseline.Pair(folder)
        distance, misfit, count = candidates(pair, truth["fixes"][2]["sample"])
        ax = axes[1, 0]
        best = int(np.argmin(misfit))
        others = np.arange(misfit.size) != best
        ax.scatter(distance[others], misfit[others], s=7, color=BLUE, linewidth=0)
        ax.scatter(distance[best], misfit[best], s=42, color=ORANGE, zorder=3)
        ax.annotate("the vector", (0.02, misfit[best]), (0.14, misfit[best] * 1.05), color=ORANGE, va="center")
        ax.set_yscale("log")
        ax.set_yticks([0.01, 0.1], ["0.01", "0.1"])
        ax.minorticks_off()
        ax.set(title=f"3  {misfit.size} vectors fit four satellites to the millimetre, one fits all {count}", xlim=(-0.04, 1.5),
               xlabel="distance from the right one (m)", ylabel="misfit of the others (wavelengths)")
        ax.grid(axis="y", color=GRID, lw=0.8)

    results = json.loads((ROOT / "docs" / "accuracy.json").read_text())
    ax = axes[1, 1]
    names = sorted({r["name"] for r in results})
    for r in results:
        k = names.index(r["name"])
        ax.scatter(k + np.linspace(-0.25, 0.25, len(r["baseline_mm"])), r["baseline_mm"], s=12, color=BLUE,
                   edgecolor="white", linewidth=0.4, zorder=3)
    ax.axhline(BASELINE_M * 1000, color=ORANGE, lw=1.4)
    ax.text(len(names) - 0.4, BASELINE_M * 1000 - 0.7, f"allowed: {BASELINE_M * 1000:g} mm", color=ORANGE, ha="right", va="top")
    ax.set(ylim=(0, 22), yticks=range(0, 21, 5), ylabel="error of the vector (mm)", title="4  Error of every fix of the reference solution")
    ax.set_xticks(range(len(names)), [n.split("_")[0] for n in names], fontsize=8)
    ax.grid(axis="y", color=GRID, lw=0.8)
    fig.tight_layout(h_pad=2.2, w_pad=2.5)
    save(fig, "overview")


def silent_loss():
    case = next(c for c in HIDDEN if c.name == "c05_car_and_base")
    at, lost = case.b.lost[0]
    with tempfile.TemporaryDirectory() as tmp:
        cap = baseline.Capture(make(case.name, tmp)[0], "b")
        channels = [c for c in baseline.track_all(cap) if c.log[0][0] < at * cap.fs and (at + 5.0) * cap.fs < c.log[-1][0]]
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 3.3), width_ratios=[1, 1.1])
    for c in channels:
        log = np.array(c.log)
        t = log[:, 0] / cap.fs
        snr = np.convolve(log[:, 7], np.ones(50) / 50, "valid")
        left.plot(t[25:25 + snr.size], 10 * np.log10(np.maximum(snr - 1, 0.1) / 0.02), color=BLUE, lw=1)
        near = np.abs(t - at) < 0.42
        right.plot(t[near] - at, log[near, 5] * 360, color=BLUE, lw=1)
    left.set(title=f"{len(channels)} satellites, tracked without a break", xlabel="time in the file (s)",
             ylabel="signal strength (dB-Hz)", ylim=(30, 50), yticks=range(30, 51, 5), xlim=(18, 51))
    right.set(title="Their carrier phases, 0.4 s around one instant", xlabel=f"time in the file, from {at:g} s (s)",
              ylabel="phase error (degrees)", xlim=(-0.4, 0.4), ylim=(-95, 95), yticks=(-90, -45, 0, 45, 90))
    right.axvline(0, color=ORANGE, lw=1.4)
    right.text(-0.02, 66, f"{lost} samples are missing here,\nexactly {lost / cap.fs * 1000:.0f} code periods", color=ORANGE,
               va="center", ha="right")
    for ax in (left, right):
        ax.grid(axis="y", color=GRID, lw=0.8)
    fig.tight_layout(w_pad=2.5)
    save(fig, "silent_loss")


def indoors():
    kept = {}

    class Kept(baseline.Indoor):
        def _correlate(self):
            kept["blocks"] = super()._correlate()
            return kept["blocks"]

    baseline.Indoor = Kept
    with tempfile.TemporaryDirectory() as tmp:
        folder, _ = make("c11_indoors", tmp)
        pair = baseline.Pair(folder)
        b = pair.b
        prn = max(b.heard, key=lambda p: b.heard[p][5])
        late, _, f, rate, _, _ = b.heard[prn]
        doppler = b._doppler(prn, b.start) + b.rate
        search = baseline.Search(b.cap, b.cap.chunk(0, 20), 300)
        coarse = round(doppler / 500.0) * 500.0
        half = coarse % 1000.0
        shift = int(round((coarse - half) * search.block_s))
        slip = search.starts * (1 + coarse / baseline.F_L1) - np.arange(search.ms) * 1e-3
        y = search.spectra[half][:, (search.k + shift) % search.n] * np.exp(-2j * np.pi * np.outer(slip, search.k / search.block_s))
        power = np.sum(np.abs(np.fft.ifft(y * search.replica[prn], axis=1))**2, 0)
    t = b.when
    c = kept["blocks"][prn]
    line = np.abs(np.exp(-2j * np.pi * (f * t + rate * (t - b.middle)**2 / 2)) @ c)**2
    lags = (np.arange(line.size) - b.LAGS) / 4 - late * baseline.CHIP_RATE
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 3.3))
    left.plot(np.arange(power.size) / power.size * 1023, power / np.median(power), color=BLUE, lw=0.8)
    left.set(title=f"PRN {prn} indoors, searched like any other satellite", xlabel="code delay (chips)", ylabel="power / noise",
             xlim=(0, 1023), ylim=(0, 2))
    right.plot(lags, line / np.median(line), color=ORANGE, lw=1.2)
    right.set(title="The same satellite with the message heard at A taken out", xlabel="code delay from where it should be (chips)",
              ylabel="power / noise", xlim=(-25, 25), ylim=(0, None))
    right.text(2, line.max() / np.median(line) * 0.93, f"{t.size * b.BLOCK:.0f} s added up as one piece", color=INK)
    for ax in (left, right):
        ax.grid(axis="y", color=GRID, lw=0.8)
    fig.tight_layout(w_pad=2.5)
    save(fig, "indoors")


if __name__ == "__main__":
    for figure in sys.argv[1:] or ("overview", "silent_loss", "indoors"):
        globals()[figure]()
