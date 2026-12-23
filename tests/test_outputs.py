"""Verifier: runs /app/baseline.py on 14 pairs of recordings it has never seen.

Every case is simulated here, from its scenario (tests/scenarios.py), so the
positions of both antennas and the time are inputs of the simulation and known
exactly. Only the samples and the two .json files reach the program. All fixes
of all cases have to be right (tests/check.py).
"""

import json
import os
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from check import check  # noqa: E402
from scenarios import HIDDEN  # noqa: E402

APP = Path(os.environ.get("APP_DIR", "/app"))
PROGRAM = APP / "baseline.py"
TIME_LIMIT = 900
JOBS = int(os.environ.get("VERIFIER_JOBS", "2"))
ENV = {**os.environ, **{f"{k}_NUM_THREADS": "1" for k in ("OMP", "OPENBLAS", "MKL")}}


def grade(name: str) -> str | None:
    """Simulates one case, runs the program on it and says what is wrong, if anything."""
    with tempfile.TemporaryDirectory(prefix="gps_") as tmp:
        folder, work = Path(tmp) / "case", Path(tmp) / "work"
        work.mkdir()
        made = subprocess.run([sys.executable, str(HERE / "make_case.py"), name, str(folder)],
                              capture_output=True, text=True, check=True, env=ENV)
        truth = json.loads(made.stdout)
        output = work / "fixes.json"
        try:
            run = subprocess.run([sys.executable, "-I", str(HERE / "sandbox.py"), str(PROGRAM), str(folder), str(output)],
                                 capture_output=True, text=True, timeout=TIME_LIMIT, cwd=work, env=ENV)
        except subprocess.TimeoutExpired:
            return f"baseline.py took more than {TIME_LIMIT} s"
        if run.returncode:
            return f"baseline.py exited with {run.returncode}: {run.stderr[-1500:]}"
        try:
            answer = json.loads(output.read_text())
        except (OSError, ValueError) as e:
            return f"no valid JSON output: {e!r}"
        return check(answer, truth)


@pytest.fixture(scope="session")
def verdicts():
    if not PROGRAM.exists():
        pytest.fail("/app/baseline.py does not exist")
    with ThreadPoolExecutor(JOBS) as pool:
        yield {c.name: pool.submit(grade, c.name) for c in HIDDEN}


@pytest.mark.parametrize("name", [c.name for c in HIDDEN])
def test_case(name, verdicts):
    problem = verdicts[name].result()
    assert problem is None, problem


def test_enough_disk_for_recordings():
    assert shutil.disk_usage(tempfile.gettempdir()).free > 2e9, "the verifier needs 2 GB of temporary space"
