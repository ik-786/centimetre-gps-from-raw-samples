"""GPS L1 C/A codes, IS-GPS-200 section 3.3.2.3."""

from __future__ import annotations

import numpy as np

CHIP_RATE = 1.023e6
CODE_LENGTH = 1023

# The two G2 stages whose sum delays G2 for each PRN (IS-GPS-200 table 3-Ia).
G2_TAPS = {
    1: (2, 6), 2: (3, 7), 3: (4, 8), 4: (5, 9), 5: (1, 9), 6: (2, 10), 7: (1, 8), 8: (2, 9),
    9: (3, 10), 10: (2, 3), 11: (3, 4), 12: (5, 6), 13: (6, 7), 14: (7, 8), 15: (8, 9), 16: (9, 10),
    17: (1, 4), 18: (2, 5), 19: (3, 6), 20: (4, 7), 21: (5, 8), 22: (6, 9), 23: (1, 3), 24: (4, 6),
    25: (5, 7), 26: (6, 8), 27: (7, 9), 28: (8, 10), 29: (1, 6), 30: (2, 7), 31: (3, 8), 32: (4, 9),
}


def ca_code(prn: int) -> np.ndarray:
    """The 1023 chips of a PRN as 0/1."""
    g1 = np.ones(10, int)
    g2 = np.ones(10, int)
    a, b = G2_TAPS[prn]
    chips = np.empty(CODE_LENGTH, np.int8)
    for i in range(CODE_LENGTH):
        chips[i] = g1[9] ^ g2[a - 1] ^ g2[b - 1]
        f1 = g1[2] ^ g1[9]
        f2 = g2[1] ^ g2[2] ^ g2[5] ^ g2[7] ^ g2[8] ^ g2[9]
        g1 = np.roll(g1, 1)
        g2 = np.roll(g2, 1)
        g1[0], g2[0] = f1, f2
    return chips
