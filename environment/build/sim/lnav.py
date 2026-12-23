"""Broadcast ephemerides and the LNAV message of IS-GPS-200, section 20.3.

An Ephemeris holds the values a satellite really broadcasts: every parameter is
already rounded to the resolution of its field. `message_bits` turns the
ephemerides of a constellation into the 50 bit/s stream of one satellite,
subframe by subframe, with parity.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace

import numpy as np

WEEK = 604800
PI = 3.1415926535898  # the value of pi the interface specification fixes
DATA_SET = 7200  # a new clock and ephemeris data set every two hours

# field: (scale factor, bits, two's complement, factor from semicircles to radians)
FIELDS = {
    "tgd": (2.0**-31, 8, True, 1), "toc": (2.0**4, 16, False, 1),
    "af2": (2.0**-55, 8, True, 1), "af1": (2.0**-43, 16, True, 1), "af0": (2.0**-31, 22, True, 1),
    "crs": (2.0**-5, 16, True, 1), "dn": (2.0**-43, 16, True, PI), "m0": (2.0**-31, 32, True, PI),
    "cuc": (2.0**-29, 16, True, 1), "e": (2.0**-33, 32, False, 1), "cus": (2.0**-29, 16, True, 1),
    "sqrta": (2.0**-19, 32, False, 1), "toe": (2.0**4, 16, False, 1),
    "cic": (2.0**-29, 16, True, 1), "omega0": (2.0**-31, 32, True, PI), "cis": (2.0**-29, 16, True, 1),
    "i0": (2.0**-31, 32, True, PI), "crc": (2.0**-5, 16, True, 1), "omega": (2.0**-31, 32, True, PI),
    "omegadot": (2.0**-43, 24, True, PI), "idot": (2.0**-43, 14, True, PI),
}


def _wrap_pi(x: float) -> float:
    return (x + PI) % (2 * PI) - PI


@dataclass(frozen=True)
class Ephemeris:
    prn: int
    toe: float  # seconds of week
    toc: float
    iodc: int
    sqrta: float
    e: float
    i0: float
    omega0: float
    omega: float
    m0: float
    dn: float
    omegadot: float
    idot: float
    cuc: float
    cus: float
    crc: float
    crs: float
    cic: float
    cis: float
    af0: float
    af1: float
    af2: float
    tgd: float
    health: int = 0
    ura: int = 0

    def raw(self, name: str) -> int:
        """The integer broadcast for a field, as an unsigned bit pattern."""
        scale, bits, signed, unit = FIELDS[name]
        value = int(round(getattr(self, name) / unit / scale))
        lo, hi = (-(1 << bits - 1), (1 << bits - 1) - 1) if signed else (0, (1 << bits) - 1)
        if not lo <= value <= hi:
            raise ValueError(f"PRN {self.prn}: {name} = {getattr(self, name)} does not fit its field")
        return value & ((1 << bits) - 1)

    def rounded(self) -> "Ephemeris":
        """The same ephemeris with every parameter rounded to its broadcast resolution."""
        values = {}
        for name, (scale, bits, signed, unit) in FIELDS.items():
            raw = self.raw(name)
            if signed and raw >> (bits - 1):
                raw -= 1 << bits
            values[name] = raw * scale * unit
        return replace(self, **values)

    def moved_to(self, toe: float, dt: float, iodc: int) -> "Ephemeris":
        """The same orbit and clock with reference time `toe`, `dt` seconds after the present one."""
        n = np.sqrt(3.986005e14) / self.sqrta**3 + self.dn
        return replace(self, toe=toe, toc=toe, iodc=iodc,
                       m0=_wrap_pi(self.m0 + n * dt), omega0=_wrap_pi(self.omega0 + self.omegadot * dt),
                       i0=self.i0 + self.idot * dt,
                       af0=self.af0 + self.af1 * dt + self.af2 * dt * dt,
                       af1=self.af1 + 2 * self.af2 * dt).rounded()


@dataclass(frozen=True)
class Klobuchar:
    """Ionospheric parameters of subframe 4, page 18."""
    alpha: tuple[float, float, float, float]
    beta: tuple[float, float, float, float]

    SCALES = (2.0**-30, 2.0**-27, 2.0**-24, 2.0**-24, 2.0**11, 2.0**14, 2.0**16, 2.0**16)

    def raw(self) -> list[int]:
        return [int(round(v / s)) & 0xFF for v, s in zip(self.alpha + self.beta, self.SCALES)]


def parity(data: int, d29: int, d30: int) -> int:
    """The 30-bit word (as transmitted) for 24 data bits after a word that ended in d29, d30."""
    d = [(data >> (23 - i)) & 1 for i in range(24)]
    taps = (
        (d29, (1, 2, 3, 5, 6, 10, 11, 12, 13, 14, 17, 18, 20, 23)),
        (d30, (2, 3, 4, 6, 7, 11, 12, 13, 14, 15, 18, 19, 21, 24)),
        (d29, (1, 3, 4, 5, 7, 8, 12, 13, 14, 15, 16, 19, 20, 22)),
        (d30, (2, 4, 5, 6, 8, 9, 13, 14, 15, 16, 17, 20, 21, 23)),
        (d30, (1, 3, 5, 6, 7, 9, 10, 14, 15, 16, 17, 18, 21, 22, 24)),
        (d29, (3, 5, 6, 8, 9, 10, 11, 13, 15, 19, 22, 23, 24)),
    )
    word = 0
    for bit in d:
        word = word << 1 | (bit ^ d30)
    for first, positions in taps:
        p = first
        for k in positions:
            p ^= d[k - 1]
        word = word << 1 | p
    return word


class _Bits:
    """Fills the 240 data bits of a subframe by the bit numbers of the interface specification."""

    def __init__(self):
        self.bits = [0] * 300

    def put(self, start: int, length: int, value: int):
        for i in range(length):
            self.bits[start - 1 + i] = value >> (length - 1 - i) & 1

    def words(self) -> list[int]:
        out = []
        for w in range(10):
            v = 0
            for b in self.bits[30 * w:30 * w + 24]:
                v = v << 1 | b
            out.append(v)
        return out


def _header(s: _Bits, tow_count: int, subframe: int):
    s.put(1, 8, 0b10001011)
    s.put(9, 14, 0b01010101010101)
    s.put(31, 17, (tow_count + 1) % (WEEK // 6))  # time of the start of the next subframe
    s.put(49, 1, 1)  # anti-spoofing is on
    s.put(50, 3, subframe)


def _subframe1(s: _Bits, eph: Ephemeris, week: int, reserved: dict[int, int]):
    s.put(61, 10, week % 1024)
    s.put(71, 2, 1)
    s.put(73, 4, eph.ura)
    s.put(77, 6, eph.health)
    s.put(83, 2, eph.iodc >> 8)
    s.put(92, 23, reserved.get(4, 0x2AAAAA))
    s.put(121, 24, reserved.get(5, 0xAAAAAA))
    s.put(151, 24, reserved.get(6, 0xAAAAAA))
    s.put(181, 16, 0xAAAA)
    s.put(197, 8, eph.raw("tgd"))
    s.put(211, 8, eph.iodc & 0xFF)
    s.put(219, 16, eph.raw("toc"))
    s.put(241, 8, eph.raw("af2"))
    s.put(249, 16, eph.raw("af1"))
    s.put(271, 22, eph.raw("af0"))


def _split(s: _Bits, msb_at: int, lsb_at: int, value: int):
    """A 32-bit field sent as 8 most significant bits in one word and 24 in the next."""
    s.put(msb_at, 8, value >> 24)
    s.put(lsb_at, 24, value & 0xFFFFFF)


def _subframe2(s: _Bits, eph: Ephemeris):
    s.put(61, 8, eph.iodc & 0xFF)
    s.put(69, 16, eph.raw("crs"))
    s.put(91, 16, eph.raw("dn"))
    _split(s, 107, 121, eph.raw("m0"))
    s.put(151, 16, eph.raw("cuc"))
    _split(s, 167, 181, eph.raw("e"))
    s.put(211, 16, eph.raw("cus"))
    _split(s, 227, 241, eph.raw("sqrta"))
    s.put(271, 16, eph.raw("toe"))


def _subframe3(s: _Bits, eph: Ephemeris):
    s.put(61, 16, eph.raw("cic"))
    _split(s, 77, 91, eph.raw("omega0"))
    s.put(121, 16, eph.raw("cis"))
    _split(s, 137, 151, eph.raw("i0"))
    s.put(181, 16, eph.raw("crc"))
    _split(s, 197, 211, eph.raw("omega"))
    s.put(241, 24, eph.raw("omegadot"))
    s.put(271, 8, eph.iodc & 0xFF)
    s.put(279, 14, eph.raw("idot"))


def _almanac(s: _Bits, eph: Ephemeris, toa: float):
    def signed(x, scale, bits):
        return int(round(x / scale)) & ((1 << bits) - 1)

    s.put(61, 2, 1)
    s.put(63, 6, eph.prn)
    s.put(69, 16, int(round(eph.e / 2.0**-21)))
    s.put(91, 8, int(toa // 4096))
    s.put(99, 16, signed(eph.i0 / PI - 0.3, 2.0**-19, 16))
    s.put(121, 16, signed(eph.omegadot / PI, 2.0**-38, 16))
    s.put(137, 8, eph.health)
    s.put(151, 24, int(round(eph.sqrta / 2.0**-11)))
    s.put(181, 24, signed(eph.omega0 / PI, 2.0**-23, 24))
    s.put(211, 24, signed(eph.omega / PI, 2.0**-23, 24))
    s.put(241, 24, signed(eph.m0 / PI, 2.0**-23, 24))
    af0 = signed(eph.af0, 2.0**-20, 11)
    s.put(271, 8, af0 >> 3)
    s.put(279, 11, signed(eph.af1, 2.0**-38, 11))
    s.put(290, 3, af0 & 7)


# subframe 4 pages that carry almanacs of satellites 25-32, and the ID of every other page
_SF4_ALMANAC = {2: 25, 3: 26, 4: 27, 5: 28, 7: 29, 8: 30, 9: 31, 10: 32}
_SF4_ID = {1: 57, 6: 57, 11: 57, 12: 62, 13: 52, 14: 53, 15: 54, 16: 57, 17: 55, 18: 56,
           19: 58, 20: 59, 21: 57, 22: 60, 23: 61, 24: 62, 25: 63}


@dataclass(frozen=True)
class Broadcast:
    """What the whole constellation transmits: one or more data sets per satellite, and the ionosphere."""
    data_sets: dict[int, dict[int, Ephemeris]]  # prn -> start of the transmission interval (absolute s) -> data
    iono: Klobuchar
    reserved: dict[int, int] = field(default_factory=dict)  # contents of reserved words 4 to 6, by word

    def ephemeris(self, prn: int, t: float) -> Ephemeris:
        """The data set transmitted at absolute GPS time t."""
        return self.data_sets[prn][int(t // DATA_SET) * DATA_SET]


def _page(s: _Bits, subframe: int, page: int, bc: Broadcast, t: int):
    prn = page if subframe == 5 else _SF4_ALMANAC.get(page)
    if prn is not None and prn in bc.data_sets:
        eph = bc.ephemeris(prn, t)
        return _almanac(s, eph, eph.toe)
    s.put(61, 2, 1)
    s.put(63, 6, 51 if (subframe, page) == (5, 25) else _SF4_ID.get(page, 0))
    if (subframe, page) == (4, 18):
        a0, a1, a2, a3, b0, b1, b2, b3 = bc.iono.raw()
        for start, value in ((69, a0), (77, a1), (91, a2), (99, a3), (107, b0), (121, b1), (129, b2), (137, b3)):
            s.put(start, 8, value)
        week = t // WEEK
        s.put(219, 8, (t % WEEK) // 4096)
        s.put(227, 8, week % 256)
        s.put(241, 8, 18)
        s.put(249, 8, (week - 100) % 256)
        s.put(257, 8, 7)
        s.put(271, 8, 18)
        return
    if page == 25:
        if subframe == 5:
            s.put(69, 8, (t % WEEK) // 4096)
            s.put(77, 8, (t // WEEK) % 256)
        return
    s.put(69, 16, 0xAAAA)
    for word in range(4, 10):
        s.put(30 * (word - 1) + 1, 24, bc.reserved.get(word, 0xAAAAAA))
    s.put(271, 22, 0x2AAAAA)


def subframe_words(bc: Broadcast, prn: int, t: int) -> list[int]:
    """The ten 24-bit data words of the subframe that starts at absolute GPS time t (a multiple of 6 s)."""
    s = _Bits()
    number = (t % 30) // 6 + 1
    _header(s, (t % WEEK) // 6, number)
    eph = bc.ephemeris(prn, t)
    if number == 1:
        _subframe1(s, eph, t // WEEK, bc.reserved)
    elif number == 2:
        _subframe2(s, eph)
    elif number == 3:
        _subframe3(s, eph)
    else:
        _page(s, number, (t % WEEK) // 30 % 25 + 1, bc, t)
    return s.words()


def message_bits(bc: Broadcast, prn: int, start: int, subframes: int) -> np.ndarray:
    """Transmitted bits (0/1) of `subframes` subframes from absolute GPS time `start`."""
    out = []
    d29 = d30 = 0  # word 10 of every subframe ends in 00
    for k in range(subframes):
        for w, data in enumerate(subframe_words(bc, prn, start + 6 * k)):
            if w in (1, 9):  # the two t bits are chosen so that the word ends in 00
                data = next(data | t for t in range(4) if parity(data | t, d29, d30) & 3 == 0)
            word = parity(data, d29, d30)
            d29, d30 = word >> 1 & 1, word & 1
            out.extend(word >> (29 - i) & 1 for i in range(30))
    return np.array(out, np.int8)
