"""How accurate the reference solution is on every case, and whether luck plays a part.

    python dev/accuracy.py [--noises 3] [--jobs 2] [--cases c01 c05] [--save docs/accuracy.json]

Noise 0 is the hidden case itself; the others are the same situation with other
noise in both recordings. The reference has to pass all of them, otherwise the
cases would be graded on the luck of one noise sequence. --save adds to the
results that are already in the file.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tests"))
from check import check  # noqa: E402
from scenarios import HIDDEN  # noqa: E402

ENV = {**os.environ, **{f"{k}_NUM_THREADS": "1" for k in ("OMP", "OPENBLAS", "MKL")}}
WORK = """
import json, sys
from dataclasses import replace
from pathlib import Path
sys.path[:0] = [{tests!r}, {solution!r}]
import baseline
from scenarios import HIDDEN
from sim.capture import simulate
case = next(c for c in HIDDEN if c.name == {name!r})
case = replace(case, a=replace(case.a, noise={noise}), b=replace(case.b, noise={noise}))
truth = simulate(case, Path({folder!r}))
print(json.dumps([truth, baseline.solve(Path({folder!r}))]))
"""


def one(name: str, noise: int) -> dict:
    with tempfile.TemporaryDirectory(prefix="gps_") as tmp:
        code = WORK.format(tests=str(ROOT / "tests"), solution=str(ROOT / "solution"), name=name, noise=noise, folder=tmp)
        out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True, env=ENV).stdout
    truth, answer = json.loads(out)
    pairs = list(zip(truth["fixes"], answer["fixes"]))
    return {"name": name, "noise": noise, "problem": check(answer, truth),
            "baseline_mm": [round(math.dist(a["baseline_m"], b["baseline_m"]) * 1e3, 2) for a, b in pairs],
            "position_m": [round(math.dist(a["position_a_m"], b["position_a_m"]), 3) for a, b in pairs],
            "time_ns": [round(abs(a["gps_tow"] - b["gps_tow"]) * 1e9, 2) for a, b in pairs]}


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--noises", type=int, default=1)
    p.add_argument("--jobs", type=int, default=2)
    p.add_argument("--cases", nargs="+", default=[""])
    p.add_argument("--save", type=Path)
    a = p.parse_args()
    results = {}
    if a.save and a.save.exists():
        results = {(r["name"], r["noise"]): r for r in json.loads(a.save.read_text())}
    names = [c.name for c in HIDDEN if c.name.startswith(tuple(a.cases))]
    with ThreadPoolExecutor(a.jobs) as pool:
        for run in [pool.submit(one, name, k) for name in names for k in range(a.noises)]:
            r = run.result()
            results[r["name"], r["noise"]] = r
            if a.save:
                a.save.write_text(json.dumps([results[k] for k in sorted(results)], indent=1) + "\n")
    print("| case | passes | worst vector | worst position of A | worst time |")
    print("|---|---|---|---|---|")
    problems = 0
    for name in sorted({name for name, _ in results}):
        mine = [r for (n, _), r in results.items() if n == name]
        worst = [max(max(r[k]) for r in mine) for k in ("baseline_mm", "position_m", "time_ns")]
        passed = sum(r["problem"] is None for r in mine)
        problems += len(mine) - passed
        print(f"| {name} | {passed} of {len(mine)} | {worst[0]:.1f} mm | {worst[1]:.1f} m | {worst[2]:.0f} ns |")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
