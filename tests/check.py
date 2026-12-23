"""Compares a solution's fixes with the truth of the simulation."""

from __future__ import annotations

import math

POSITION_M = 10.0
BASELINE_M = 0.02
TIME_S = 1e-7


def check(answer, truth: dict) -> str | None:
    """None if every fix is right, otherwise what is wrong with the first one that is not."""
    try:
        fixes = {int(f["sample"]): f for f in answer["fixes"]}
    except (KeyError, TypeError, ValueError) as e:
        return f"output is not {{'fixes': [{{'sample': ...}}, ...]}}: {e!r}"
    for want in truth["fixes"]:
        got = fixes.get(want["sample"])
        if got is None:
            return f"no fix for sample {want['sample']}"
        at = f"sample {want['sample']}: "
        try:
            week, tow = got["gps_week"], float(got["gps_tow"])
            position = [float(x) for x in got["position_a_m"]]
            baseline = [float(x) for x in got["baseline_m"]]
        except (KeyError, TypeError, ValueError) as e:
            return at + f"incomplete fix: {e!r}"
        if len(position) != 3 or len(baseline) != 3 or not all(map(math.isfinite, position + baseline + [tow])):
            return at + "position and baseline must be three finite numbers each"
        if week != want["gps_week"]:
            return at + f"GPS week {week}, not {want['gps_week']}"
        error = abs(tow - want["gps_tow"])
        if error > TIME_S:
            return at + f"time is {error * 1e6:.3f} microseconds off (allowed {TIME_S * 1e6:g})"
        error = math.dist(position, want["position_a_m"])
        if error > POSITION_M:
            return at + f"position of A is {error:.1f} m off (allowed {POSITION_M:g} m)"
        error = math.dist(baseline, want["baseline_m"])
        if error > BASELINE_M:
            return at + f"baseline is {error:.3f} m off (allowed {BASELINE_M:g} m)"
    return None
