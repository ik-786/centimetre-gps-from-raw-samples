"""Shows that every case can be solved from what is in its two recordings.

    python dev/check_scenarios.py

For each hidden and example case, allowing two seconds to find the satellites
again after the start, a lost buffer or a tunnel:

- every epoch lies in unbroken stretches of both recordings that contain a
  complete subframe, so the time can be read on both sides of every loss;
- at least seven good satellites are received by both antennas, with a complete
  data set in one of the recordings;
- leaving out as many satellites as are wrong, and any others than those,
  leaves code residuals that no receiver can miss;
- no wrong set of whole cycles comes near to explaining the carrier phases, and
  the right one gives the baseline five times better than required.
"""

from __future__ import annotations

import itertools
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "tests"), str(ROOT / "environment" / "build")]
import scenarios  # noqa: E402
from check import BASELINE_M, POSITION_M  # noqa: E402
from make_examples import EXAMPLES  # noqa: E402
from sim import capture  # noqa: E402

SETTLE = 2.0  # s without measurements after every start
AVERAGE = 5.0  # s of code measurements behind one position
WAVE = capture.C / capture.F_L1
REACH = 5.0  # m around the code solution in which whole cycles are searched
INDOOR = 25.0  # dB-Hz: below, a satellite cannot be tracked by itself


def spans(rec):
    """Unbroken stretches (start, end) in seconds of the file, without their first two seconds."""
    cuts = sorted([(0.0, 0.0)] + [(at, at) for at, _ in rec.lost] + list(rec.outages))
    ends = [c[0] for c in cuts[1:]] + [rec.duration]
    return [(c[1] + SETTLE, end) for c, end in zip(cuts, ends)]


def file_time(rec, t):
    """File time (s) at which something is recorded that happens `t` seconds after the first sample."""
    fs = rec.radio.sample_rate
    for at, count in rec.lost:
        if t > at + count / fs:
            t -= count / fs
        elif t > at:
            t = at
    return t


def subframes(case, rec, bc, prn):
    """(file time of start, of end, number, issue of data) of every subframe of one satellite."""
    lead = case.lead + rec.delay
    delay = float(capture.Link(case, rec, bc, prn).look(np.array([lead]))[2][0]) / capture.C
    first = int(lead // 6) - 1
    out = []
    for k in range(first, first + int((rec.duration + capture.lost_time(rec)) // 6) + 4):
        a = 6 * k + delay - lead
        start = case.base + 6 * k
        out.append((file_time(rec, a), file_time(rec, a + 6), start % 30 // 6 + 1, bc.ephemeris(prn, start).iodc))
    return out


def directions(case, rec, bc, prns, t):
    """Unit vectors to satellites at `t` seconds after the first sample of A."""
    rows = []
    for prn in prns:
        r, sat, distance = capture.Link(case, rec, bc, prn).look(np.array([case.lead + t]))
        rows.append((sat - r)[:, 0] / distance[0])
    return np.array(rows)


def code_sigma(cn0):
    """Standard deviation (m) of a code measurement averaged for AVERAGE seconds, half-chip correlator."""
    linear = 10**(cn0 / 10)
    return capture.C / 1.023e6 * np.sqrt(0.5 / (4 * linear * AVERAGE) * (1 + 2 / (1.5 * linear * 0.02)))


def phase_sigma(cn0, seconds):
    """Standard deviation of a carrier phase (cycles), integrated coherently."""
    return 1 / np.sqrt(2 * 10**(cn0 / 10) * seconds) / (2 * np.pi)


def fault_margin(case, rec, bc, use, wrong):
    """Largest residual (m) left by the best choice that keeps a wrong satellite in."""
    everyone = use + list(wrong)
    g = np.column_stack([directions(case, rec, bc, everyone, case.epochs[len(case.epochs) // 2]), np.ones(len(everyone))])
    error = np.array([wrong.get(p, 0.0) for p in everyone])
    margin = np.inf
    for out in itertools.combinations(range(len(everyone)), len(wrong)):
        keep = [i for i in range(len(everyone)) if i not in out]
        if any(error[keep]):
            a, b = g[keep], error[keep]
            margin = min(margin, np.abs(b - a @ np.linalg.lstsq(a, b, rcond=None)[0]).max())
    return margin


def whole_cycles_margin(case, bc, use, epoch, still):
    """Root mean square misfit (cycles) of the best wrong set of whole numbers.

    Over the unbroken stretch around an epoch, at most 20 seconds to either side.
    """
    def stretch(rec, t):
        at = file_time(rec, t - rec.delay)
        return next((s for s in spans(rec) if s[0] <= at <= s[1]), None)

    here = [stretch(rec, epoch) for rec in (case.a, case.b)]
    moments = [m for m in np.arange(-20.0, 20.1, 2.5)
               if [stretch(rec, epoch + m) for rec in (case.a, case.b)] == here]
    g = np.array([directions(case, case.b, bc, use, epoch + m) for m in moments]) / WAVE
    middle = g[moments.index(0.0)]
    slope = middle[1:] - middle[0]
    three = list(max(itertools.combinations(range(len(use) - 1), 3), key=lambda c: abs(np.linalg.det(slope[list(c)]))))
    reach = [np.floor(REACH * np.linalg.norm(slope[c])) for c in three]
    grids = [np.arange(-r, r + 1) for r in reach]
    whole = np.stack(np.meshgrid(*grids, indexing="ij"), -1).reshape(-1, 3)
    shift = -whole @ np.linalg.inv(slope[three]).T
    shift = shift[np.linalg.norm(shift, axis=1) < REACH]
    rest = -shift @ slope.T
    near = np.rint(rest)
    numbers = np.unique(near[np.argsort(np.sum((rest - near)**2, 1))[:500]], axis=0)
    numbers = numbers[np.any(numbers != 0, 1)]
    full = np.column_stack([np.zeros(len(numbers)), numbers])
    full = full - full.mean(1, keepdims=True)
    turn = g - g.mean(1, keepdims=True)
    if still:
        a = turn.reshape(-1, 3)
        b = np.tile(full, len(g))
        total = np.sum((b - b @ np.linalg.pinv(a).T @ a.T)**2, 1)
    else:
        total = sum(np.sum((full - full @ np.linalg.pinv(a).T @ a.T)**2, 1) for a in turn)
    return float(np.sqrt(total.min() / (len(g) * len(use))))


def main() -> int:
    problems = 0
    print("| case | common good satellites | A, code, 1 sigma | wrong satellites: misfit of a wrong choice |"
          " baseline, 1 sigma | whole cycles: noise | misfit of the best wrong set |")
    print("|---|---|---|---|---|---|---|")
    for case in scenarios.HIDDEN + EXAMPLES:
        bc = capture.broadcast(case)
        sides = {"a": case.a, "b": case.b}
        view = {k: capture.in_view(case, r, bc) for k, r in sides.items()}
        cn0 = {k: {p: capture.strength(r, p, view[k][p]) for p in view[k]} for k, r in sides.items()}
        still = np.median(list(cn0["b"].values())) < INDOOR
        errors = []
        complete = set()
        for k, rec in sides.items():
            for p in view[k]:
                whole = [(n, i) for a, b, n, i in subframes(case, rec, bc, p)
                         if cn0[k][p] > INDOOR and any(s <= a and b <= e for s, e in spans(rec))]
                if any({1, 2, 3} <= {n for n, i in whole if i == issue} for _, issue in whole):
                    complete.add(p)
        good = [p for p in view["a"] if p in view["b"] and p in complete and not case.health.get(p)
                and p not in case.clock_error and p not in case.a.reflected and p not in case.b.reflected]
        for e in case.epochs:
            for k, rec in sides.items():
                at = file_time(rec, e - rec.delay)
                span = next((s for s in spans(rec) if s[0] <= at <= s[1] - (0.5 if s[1] == rec.duration else SETTLE)), None)
                timed = span and (still and k == "b" or any(span[0] <= a and b <= span[1]
                                                            for a, b, *_ in subframes(case, rec, bc, good[0])))
                if not timed:
                    errors.append(f"no time of week in recording {k} around the epoch at {e} s")
        margin = np.inf
        for k, rec in sides.items():
            wrong = {p: case.clock_error.get(p, 0.0) + rec.reflected.get(p, 0.0) for p in view[k]
                     if (p in case.clock_error or p in rec.reflected) and not case.health.get(p) and p in complete}
            if wrong:
                margin = min(margin, fault_margin(case, rec, bc, good, wrong))
        epoch = case.epochs[len(case.epochs) // 2]
        u = directions(case, case.a, bc, good, epoch)
        h = np.column_stack([u, np.ones(len(good))]) / code_sigma(np.array([cn0["a"][p] for p in good]))[:, None]
        sigma_a = float(np.sqrt(np.trace(np.linalg.inv(h.T @ h)[:3, :3])))
        seconds = {k: 30.0 if still and k == "b" else 0.28 for k in sides}
        noise = np.sqrt(sum(phase_sigma(np.array([cn0[k][p] for p in good]), seconds[k])**2 for k in sides))
        h = np.column_stack([u / WAVE, np.ones(len(good))]) / noise[:, None]
        sigma_b = float(np.sqrt(np.trace(np.linalg.inv(h.T @ h)[:3, :3])))
        cycles = min(whole_cycles_margin(case, bc, good, e, still) for e in case.epochs)
        rms = float(np.sqrt(np.mean(noise**2)))
        if len(good) < 7:
            errors.append("fewer than seven good satellites")
        if 5 * sigma_a > POSITION_M or 5 * sigma_b > BASELINE_M:
            errors.append("tolerance too tight")
        if margin < 20:
            errors.append("wrong satellites cannot be told from good ones")
        if cycles < 3 * rms:
            errors.append("whole cycles are not certain")
        problems += bool(errors)
        print(f"| {case.name} | {len(good)} | {sigma_a:.2f} m | {'' if margin == np.inf else f'{margin:.0f} m'} |"
              f" {sigma_b * 1000:.1f} mm | {rms:.4f} | {cycles:.4f} |{'  <-- ' + '; '.join(errors) if errors else ''}")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
