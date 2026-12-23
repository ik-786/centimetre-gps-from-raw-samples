"""Simulator of raw GPS L1 C/A recordings.

    codes.py     C/A spreading codes
    lnav.py      broadcast ephemerides and the LNAV message, bit by bit
    orbit.py     satellite positions and clocks, and a constellation
    motion.py    antennas that stand, drive, fly or orbit
    capture.py   propagation, radio front ends, interference, sample files

Everything the verifier compares with (where the antenna was, how fast it
moved, what time it was) is an input of the simulation, not a measurement.
"""
