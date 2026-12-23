"""Checks the tables of environment/app/docs/L1CA.md against the simulator.

The agent only sees the document, so a wrong bit number or scale factor there
would make the task unfair. Every field of the tables is read from a subframe
built by the simulator, at the bits the document gives, and compared with the
ephemeris that went in. Also checks the codes' table and first chips.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tests"))
from sim import lnav, orbit  # noqa: E402
from sim.codes import G2_TAPS, ca_code  # noqa: E402

DOC = (ROOT / "environment" / "app" / "docs" / "L1CA.md").read_text()


def tables():
    """name -> (list of (first, last) bit ranges, signed, scale, unit), by section heading."""
    out = {}
    for title, body in re.findall(r"\*\*(Subframe \d[^*]*)\*\*(.*?)(?=\n\*\*|\n## )", DOC, re.S):
        for row in re.findall(r"^\| (.+) \|$", body, re.M):
            cells = [c.strip() for c in row.split("|")]
            if len(cells) == 4 and re.match(r"\d", cells[1]):
                spans = [(int(a), int(b or a)) for a, b in re.findall(r"(\d+)(?:-(\d+))?", cells[1].split("(")[0])]
                scale = re.sub(r"\^", "**", cells[2])
                out[title[9], cells[0]] = (spans, "signed" in cells[1], eval(scale) if scale else 1, cells[3])
    return out


def read(words, spans, signed):
    bits = "".join(f"{w:024b}" + "0" * 6 for w in words)
    raw = "".join(bits[a - 1:b] for a, b in spans)
    value = int(raw, 2)
    return value - (1 << len(raw)) if signed and raw[0] == "1" else value


def main() -> int:
    rng = np.random.default_rng(1)
    iono = lnav.Klobuchar((3.073e-8, 2.235e-8, -1.192e-7, -1.192e-7), (139264.0, 131072.0, -65536.0, -524288.0))
    week = 2410
    start = week * lnav.WEEK + 750 * 13 + 17 * 30  # a frame with page 18
    bc = orbit.constellation(rng, start, start + 60, iono, health={k: 0b101010 for k in range(1, 33)})
    checked = 0
    for prn in sorted(bc.data_sets):
        eph = bc.ephemeris(prn, start)
        for (number, name), (spans, signed, scale, unit) in tables().items():
            value = read(lnav.subframe_words(bc, prn, start + 6 * (int(number) - 1)), spans, signed) * scale
            if "semicircles" in unit and "/semicircle" not in unit:
                value *= lnav.PI
            if name.startswith("week"):
                want = week % 1024
            elif name.startswith("health"):
                want = eph.health
            elif name.startswith("IODC, two"):
                want = eph.iodc >> 8
            elif name.startswith(("IODC, eight", "IODE")):
                want = eph.iodc & 0xFF
            elif name.startswith(("alpha", "beta")):
                k = int(name[-1])
                want = (iono.alpha if name.startswith("alpha") else iono.beta)[k]
                if abs(value - want) > scale / 2:
                    raise SystemExit(f"{name}: document gives {value}, sent {want}")
                want = value
            else:
                want = getattr(eph, name)
            if not np.isclose(value, want, rtol=1e-12, atol=0):
                raise SystemExit(f"PRN {prn} subframe {number} {name}: document gives {value}, sent {want}")
            checked += 1
    names = {n for _, n in tables()}
    missing = set(lnav.FIELDS) - names
    if missing:
        raise SystemExit(f"fields without a row in the document: {missing}")
    taps = {int(p): (int(a), int(b)) for p, a, b in re.findall(r"\| (\d+) \| (\d+), (\d+) (?=\|)", DOC)}
    if taps != G2_TAPS:
        raise SystemExit(f"code table differs: {set(taps.items()) ^ set(G2_TAPS.items())}")
    for bit in range(1 << 12):  # parity equations, on random words
        data, d29, d30 = int(rng.integers(1 << 24)), bit & 1, bit >> 1 & 1
        d = [None] + [data >> (24 - i) & 1 for i in range(1, 25)]
        sent = lnav.parity(data, d29, d30)
        for name, rule in re.findall(r"^(D2[5-9]|D30) = (.+)$", DOC, re.M):
            value = 0
            for term in rule.split(" ^ "):
                value ^= {"D29*": d29, "D30*": d30}.get(term) if term[0] == "D" else d[int(term[1:])]
            if value != sent >> (30 - int(name[1:])) & 1:
                raise SystemExit(f"parity bit {name} differs")
    for prn, chips in ((1, "1100100000"), (19, "1110011011")):
        if "".join(map(str, ca_code(prn)[:10])) != chips or chips not in DOC:
            raise SystemExit(f"first chips of PRN {prn} differ")
    print(f"{checked} fields read at the documented bits, parity, 32 codes: all as sent")
    return 0


if __name__ == "__main__":
    sys.exit(main())
