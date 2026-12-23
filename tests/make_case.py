"""Simulates one hidden case into a directory and prints its truth as JSON.

    python make_case.py NAME DIRECTORY
"""

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from scenarios import HIDDEN  # noqa: E402
from sim.capture import simulate  # noqa: E402

if __name__ == "__main__":
    case = next(c for c in HIDDEN if c.name == sys.argv[1])
    print(json.dumps(simulate(case, Path(sys.argv[2]))))
