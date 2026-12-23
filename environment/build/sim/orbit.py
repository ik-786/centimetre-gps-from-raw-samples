"""Satellite positions and clocks from broadcast ephemerides, and a constellation to broadcast them."""

from __future__ import annotations

from dataclasses import replace

import numpy as np

from .lnav import DATA_SET, PI, WEEK, Broadcast, Ephemeris, Klobuchar

C = 299792458.0
MU = 3.986005e14
OMEGA_E = 7.2921151467e-5
F_REL = -4.442807633e-10


def half_week(t):
    """Wraps a time difference into the half weeks around zero."""
    return (t + WEEK / 2) % WEEK - WEEK / 2


def _anomaly(eph: Ephemeris, tk):
    mk = eph.m0 + (np.sqrt(MU) / eph.sqrta**3 + eph.dn) * tk
    ek = mk
    for _ in range(12):
        ek = ek - (ek - eph.e * np.sin(ek) - mk) / (1 - eph.e * np.cos(ek))
    return ek


def position(eph: Ephemeris, tow) -> np.ndarray:
    """Earth-fixed position (3, n) at GPS time of week tow, IS-GPS-200 table 20-IV."""
    tk = half_week(np.asarray(tow, float) - eph.toe)
    ek = _anomaly(eph, tk)
    phi = np.arctan2(np.sqrt(1 - eph.e**2) * np.sin(ek), np.cos(ek) - eph.e) + eph.omega
    s2, c2 = np.sin(2 * phi), np.cos(2 * phi)
    u = phi + eph.cus * s2 + eph.cuc * c2
    r = eph.sqrta**2 * (1 - eph.e * np.cos(ek)) + eph.crs * s2 + eph.crc * c2
    i = eph.i0 + eph.idot * tk + eph.cis * s2 + eph.cic * c2
    node = eph.omega0 + (eph.omegadot - OMEGA_E) * tk - OMEGA_E * eph.toe
    x, y = r * np.cos(u), r * np.sin(u)
    return np.array([x * np.cos(node) - y * np.cos(i) * np.sin(node),
                     x * np.sin(node) + y * np.cos(i) * np.cos(node),
                     y * np.sin(i)])


def clock(eph: Ephemeris, tow) -> np.ndarray:
    """How far the satellite's L1 C/A signal is ahead of GPS time (s)."""
    dt = half_week(np.asarray(tow, float) - eph.toc)
    ek = _anomaly(eph, half_week(np.asarray(tow, float) - eph.toe))
    return (eph.af0 + eph.af1 * dt + eph.af2 * dt * dt
            + F_REL * eph.e * eph.sqrta * np.sin(ek) - eph.tgd)


def constellation(rng: np.random.Generator, t0: int, t1: int, iono: Klobuchar,
                  health: dict[int, int] | None = None, reserved: dict[int, int] | None = None) -> Broadcast:
    """31 satellites in six planes, with the data sets they broadcast between absolute times t0 and t1.

    The data sets of one satellite describe one orbit: each is the last one
    moved to its own reference time and rounded to the broadcast resolution, so
    they agree to a few centimetres. As in the real system, a data set's
    reference time lies in the middle of its four-hour fit interval, two hours
    after its transmission starts.
    """
    prns = rng.permutation(np.arange(1, 33))[:31]
    slots = [(plane, k) for plane in range(6) for k in range(6 if plane == 0 else 5)]
    first, last = int(t0 // DATA_SET) * DATA_SET, int(t1 // DATA_SET) * DATA_SET
    twist, spin = rng.uniform(-np.pi, np.pi, 2)
    sets = {}
    for prn, (plane, k) in zip(prns, slots):
        toe = (last + DATA_SET) % WEEK
        e = rng.uniform(0.0008, 0.019)
        omega = rng.uniform(-np.pi, np.pi)
        in_plane = 2 * np.pi * k / (6 if plane == 0 else 5) + plane * 0.7 + rng.normal(0, 0.12) + spin
        wrap = lambda x: (x + np.pi) % (2 * np.pi) - np.pi  # noqa: E731
        eph = Ephemeris(
            prn=int(prn), toe=toe, toc=toe, iodc=int(rng.integers(0, 1024)),
            sqrta=5153.65 + rng.normal(0, 0.03), e=e,
            i0=np.radians(55 + rng.normal(0, 0.6)), omega0=wrap(plane * np.pi / 3 + rng.normal(0, 0.02) + twist),
            omega=omega, m0=wrap(in_plane - omega), dn=rng.uniform(4e-9, 5.2e-9),
            omegadot=-rng.uniform(7.7e-9, 8.4e-9), idot=rng.uniform(-5e-10, 5e-10),
            cuc=rng.uniform(-6e-6, 6e-6), cus=rng.uniform(2e-6, 1.1e-5),
            crc=rng.uniform(150, 350), crs=rng.uniform(-120, 120),
            cic=rng.uniform(-2.5e-7, 2.5e-7), cis=rng.uniform(-2.5e-7, 2.5e-7),
            af0=rng.uniform(-6e-4, 6e-4), af1=rng.uniform(-1.2e-11, 1.2e-11), af2=0.0,
            tgd=rng.uniform(-2.1e-8, 5e-9), health=(health or {}).get(int(prn), 0)).rounded()
        sets[int(prn)] = {last: eph}
        for start in range(last - DATA_SET, first - 1, -DATA_SET):
            older = eph.moved_to((start + DATA_SET) % WEEK, start - last, (eph.iodc - (last - start) // DATA_SET) % 1024)
            sets[int(prn)][start] = replace(older, health=eph.health)
    return Broadcast(sets, iono, reserved or {})


def final_ephemeris(bc: Broadcast, prn: int) -> Ephemeris:
    """The orbit and clock the simulated satellite really follows."""
    return bc.data_sets[prn][max(bc.data_sets[prn])]


__all__ = ["C", "MU", "OMEGA_E", "F_REL", "PI", "half_week", "position", "clock", "constellation", "final_ephemeris"]
