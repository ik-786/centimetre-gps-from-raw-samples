"""Runs the task's verifier on this machine, without Docker.

    python scripts/run_local.py --oracle          # reference solution, expect reward 1
    python scripts/run_local.py --null            # no program, expect reward 0
    python scripts/run_local.py --wrong NAME      # reference with one mistake, expect reward 0
    python scripts/run_local.py --solution FILE   # any candidate program

It mirrors the container layout in a scratch directory (APP_DIR, TESTS_DIR,
LOGS_DIR). A full run simulates 14 cases and takes about half an hour on two
cores.

    python scripts/run_local.py --matrix [--cases c05 c11] [--wrongs NAME ...] [--save DIR]
    python scripts/run_local.py --summary DIR

The matrix shows which case catches which mistake. It simulates every case once
and runs the reference and all wrong programs on it. Tracking is most of the
work, so mistakes that lie behind it reuse the reference's channels. --save
keeps the result of every case, and --summary puts them together; CI uses this
to spread the matrix over many machines.
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import signal
import subprocess
import sys
import tempfile
import types
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

os.environ.update({f"{k}_NUM_THREADS": "1" for k in ("OMP", "OPENBLAS", "MKL")})  # one core per program
ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "validation"), str(ROOT / "tests")]
import wrong_solutions  # noqa: E402
from check import check  # noqa: E402
from scenarios import HIDDEN  # noqa: E402
from sim.capture import simulate  # noqa: E402

REFERENCE = ROOT / "solution" / "baseline.py"
BEHIND_TRACKING = "# --- data message"
TIME_LIMIT = 900  # s for one case, as in tests/test_outputs.py


def variant(name: str) -> str:
    source = REFERENCE.read_text()
    if name == "reference":
        return source
    return wrong_solutions.apply(source, [w for w in wrong_solutions.WRONG if w.name == name])


def run(mode: str, name: str | None = None, candidate: Path | None = None) -> int:
    with tempfile.TemporaryDirectory(prefix="gps_task_") as tmp:
        tmp = Path(tmp)
        app, tests, logs = tmp / "app", tmp / "tests", tmp / "logs"
        shutil.copytree(ROOT / "environment" / "app", app)
        shutil.copytree(ROOT / "tests", tests)
        env = {**os.environ, "APP_DIR": str(app), "TESTS_DIR": str(tests), "LOGS_DIR": str(logs),
               "PATH": f"{Path(sys.executable).parent}{os.pathsep}{os.environ['PATH']}"}
        if mode == "oracle":
            subprocess.run(["bash", str(ROOT / "solution" / "solve.sh")], env=env, check=True)
        elif mode == "wrong":
            (app / "baseline.py").write_text(variant(name))
        elif mode == "candidate":
            shutil.copy(candidate, app / "baseline.py")
        proc = subprocess.run(["bash", str(tests / "test.sh")], env=env, capture_output=True, text=True)
        print(proc.stdout[-4000:])
        return int((logs / "reward.txt").read_text().strip())


# --- which case catches which mistake ---------------------------------------


def _module(name: str) -> types.ModuleType:
    module = types.ModuleType(name)
    exec(compile(variant(name), name, "exec"), module.__dict__)
    return module


def _track(folder: str, which: str) -> list[dict]:
    """The reference's channels in one recording, without the recording itself."""
    module = _module("reference")
    channels = module.track_all(module.Capture(Path(folder), which))
    return [{k: v for k, v in vars(c).items() if k != "cap"} for c in channels]


def _too_long(*_):
    raise TimeoutError(f"more than {TIME_LIMIT} s")


def _judge(name: str, folder: str, truth: dict, channels: dict | None) -> tuple[str, str | None]:
    """What is wrong with one program's output on one case (None if nothing)."""
    module = _module(name)
    signal.signal(signal.SIGALRM, _too_long)
    signal.alarm(TIME_LIMIT)
    if channels:
        module.track_all = lambda cap: [types.SimpleNamespace(cap=cap, **c) for c in channels[cap.meta["file"][0]]]
    try:
        return name, check(json.loads(json.dumps(module.solve(Path(folder)))), truth)
    except Exception as e:  # noqa: BLE001  (whatever a wrong program runs into)
        return name, f"crash: {e!r}"
    finally:
        signal.alarm(0)


def matrix(cases: list[str], wrongs: list[str], jobs: int, save: Path | None) -> int:
    names = wrongs or [w.name for w in wrong_solutions.WRONG]
    shared = variant("reference").split(BEHIND_TRACKING)[0]
    early = {n for n in names if variant(n).split(BEHIND_TRACKING)[0] != shared}
    results = {}
    for case in HIDDEN:
        if cases and not any(case.name.startswith(n) for n in cases):
            continue
        with tempfile.TemporaryDirectory(prefix="gps_") as tmp, ProcessPoolExecutor(jobs) as pool:
            truth = simulate(case, Path(tmp))
            tracked = {which: pool.submit(_track, tmp, which) for which in "ab"}
            tracked = {which: f.result() for which, f in tracked.items()}
            running = [pool.submit(_judge, n, tmp, truth, None if n in early else tracked) for n in ["reference"] + names]
            results[case.name] = dict(f.result() for f in running)
        failed = [n for n in names if results[case.name][n]]
        print(f"{case.name}: reference {'FAILS' if results[case.name]['reference'] else 'passes'}, "
              f"catches {len(failed)}: {' '.join(failed)}", flush=True)
        if save:
            save.mkdir(parents=True, exist_ok=True)
            (save / f"{case.name}.json").write_text(json.dumps(results[case.name], indent=1) + "\n")
    print()
    return summary(results, names, complete=not cases)


def summary(results: dict[str, dict], names: list[str], complete: bool = True) -> int:
    cases = sorted(results)
    print("| program | cases it fails | which |")
    print("|---|---|---|")
    problems = 0
    for name in ["reference"] + names:
        failed = [c for c in cases if results[c][name]]
        print(f"| `{name}` | {len(failed)} of {len(cases)} | {' '.join(c.split('_')[0] for c in failed)} |")
        problems += bool(failed) if name == "reference" else complete and not failed
    if complete and len(cases) != len(HIDDEN):
        print(f"results of {len(HIDDEN) - len(cases)} cases are missing")
        problems += 1
    return 1 if problems else 0


def main() -> int:
    everything = [w.name for w in wrong_solutions.WRONG]
    p = argparse.ArgumentParser()
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--oracle", action="store_true")
    g.add_argument("--null", action="store_true")
    g.add_argument("--wrong", choices=everything)
    g.add_argument("--solution", type=Path)
    g.add_argument("--matrix", action="store_true")
    g.add_argument("--summary", type=Path)
    p.add_argument("--cases", nargs="+", default=[])
    p.add_argument("--wrongs", nargs="+", default=[], choices=everything)
    p.add_argument("--save", type=Path)
    p.add_argument("--jobs", type=int, default=os.cpu_count() or 1)
    a = p.parse_args()
    if a.matrix:
        return matrix(a.cases, a.wrongs, a.jobs, a.save)
    if a.summary:
        return summary({f.stem: json.loads(f.read_text()) for f in a.summary.rglob("c*.json")}, everything)
    if a.solution:
        reward, want = run("candidate", candidate=a.solution), None
    elif a.wrong:
        reward, want = run("wrong", a.wrong), 0
    else:
        reward, want = run("oracle" if a.oracle else "null"), int(a.oracle)
    print(f"reward: {reward}")
    return 0 if want is None or reward == want else 1


if __name__ == "__main__":
    sys.exit(main())
