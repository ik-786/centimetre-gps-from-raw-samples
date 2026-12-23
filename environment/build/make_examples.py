"""Simulates the two example cases while the image is built.

    python make_examples.py /app/examples

Only the finished recordings end up in the image, not the simulator.
"""

import json
import sys
from pathlib import Path

from sim.capture import Case, Radio, Recording, simulate
from sim.motion import Moving, Standing

EXAMPLES = [
    Case(
        "terrace", 11, week=2412, tow=374408.4417,
        a=Recording(Standing(38.71390, -9.13340, 151.0), Radio("ci8", 2.6e6, oscillator_ppm=-0.8, oscillator_drift=0.001),
                    duration=40.0),
        b=Recording(Standing(38.71436, -9.13291, 148.6), Radio("ci8", 2.6e6, oscillator_ppm=1.4), delay=0.412, duration=40.0),
        epochs=(2.6, 12.0117, 21.3, 30.0, 37.9),
        about="Two terraces in the open, 66 m apart, good radios."),
    Case(
        "boat", 24, week=2399, tow=145977.0833,
        a=Recording(Standing(41.0231, 28.9874, 46.0), Radio("ci8", 2.4e6, oscillator_ppm=0.5), duration=46.0),
        b=Recording(Moving(41.0225, 28.9924, 41.0, speed=9.5, heading=205.0, heading_changes=((9.0, 23.0, -70.0),)),
                    Radio("cu8", 2.4e6, oscillator_ppm=23.7, oscillator_drift=0.004, tolerance_ppm=30, noise_rms=16,
                          dc_offset=0.9 + 1.4j), delay=-0.756, duration=46.0, cn0_zenith=46.0, cn0_horizon=38.0,
                    lost=((27.4, 98304),)),
        health={18: 0b111111}, clock_error={18: 520.0},
        epochs=(3.0, 14.9, 24.1, 34.2, 43.5),
        about="A boat in a turn passes the quay; poor oscillator, one buffer of samples lost, one unhealthy satellite."),
]

if __name__ == "__main__":
    for case in EXAMPLES:
        folder = Path(sys.argv[1]) / case.name
        truth = simulate(case, folder)
        (folder / "expected.json").write_text(json.dumps(truth, indent=2) + "\n")
