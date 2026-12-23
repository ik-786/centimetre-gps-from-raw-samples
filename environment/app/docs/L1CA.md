# GPS L1 C/A for receiver writers

The parts of the GPS interface specification (IS-GPS-200) that a C/A code receiver needs. All angles
in the message are in semicircles; multiply by pi = 3.1415926535898 to get radians.

## 1. The signal

Every satellite transmits on 1575.42 MHz the product of

- its C/A code: 1023 chips at 1.023 Mchip/s, so it repeats every millisecond;
- its navigation message: 50 bit/s, so one bit lasts 20 code periods;
- the carrier.

A 0 is transmitted as +1 and a 1 as -1. Code, bits and carrier come from one satellite clock. By that
clock, code periods start at whole milliseconds, bits at multiples of 20 ms and subframes at
multiples of 6 s, all counted from the start of the GPS week.

The code of a satellite is the sum modulo 2 of two sequences G1 and G2 of ten-stage shift registers,
both started with all ones:

- G1 feeds back the sum of stages 3 and 10, and its output is stage 10.
- G2 feeds back the sum of stages 2, 3, 6, 8, 9 and 10. Its output for a satellite is the sum of the
  two stages in the table.

| PRN | stages | PRN | stages | PRN | stages | PRN | stages |
|---|---|---|---|---|---|---|---|
| 1 | 2, 6 | 9 | 3, 10 | 17 | 1, 4 | 25 | 5, 7 |
| 2 | 3, 7 | 10 | 2, 3 | 18 | 2, 5 | 26 | 6, 8 |
| 3 | 4, 8 | 11 | 3, 4 | 19 | 3, 6 | 27 | 7, 9 |
| 4 | 5, 9 | 12 | 5, 6 | 20 | 4, 7 | 28 | 8, 10 |
| 5 | 1, 9 | 13 | 6, 7 | 21 | 5, 8 | 29 | 1, 6 |
| 6 | 2, 10 | 14 | 7, 8 | 22 | 6, 9 | 30 | 2, 7 |
| 7 | 1, 8 | 15 | 8, 9 | 23 | 1, 3 | 31 | 3, 8 |
| 8 | 2, 9 | 16 | 9, 10 | 24 | 4, 6 | 32 | 4, 9 |

The first ten chips of PRN 1 are 1100100000 (octal 1440), of PRN 19 1110011011 (octal 1633). Codes of
different satellites are not quite orthogonal: one leaks into the correlator of another at up to -21 dB,
more often at -24 dB.

## 2. The message

A frame of 1500 bits (30 s) has five subframes of 300 bits (6 s), a subframe has ten words of 30 bits.
Bits of a subframe are numbered from 1; the most significant bit of every field comes first.
Subframe 1 starts at multiples of 30 s from the start of the week. Subframes 4 and 5 go through 25
pages; page 1 starts at the start of the week and at every multiple of 750 s after it.

**Parity.** A word has 24 data bits d1..d24 and 6 parity bits. The transmitted bits D1..D30 also
depend on the last two transmitted bits D29\*, D30\* of the word before:

```
D1..D24 = d1..d24, each xor D30*
D25 = D29* ^ d1 ^ d2 ^ d3 ^ d5 ^ d6 ^ d10 ^ d11 ^ d12 ^ d13 ^ d14 ^ d17 ^ d18 ^ d20 ^ d23
D26 = D30* ^ d2 ^ d3 ^ d4 ^ d6 ^ d7 ^ d11 ^ d12 ^ d13 ^ d14 ^ d15 ^ d18 ^ d19 ^ d21 ^ d24
D27 = D29* ^ d1 ^ d3 ^ d4 ^ d5 ^ d7 ^ d8 ^ d12 ^ d13 ^ d14 ^ d15 ^ d16 ^ d19 ^ d20 ^ d22
D28 = D30* ^ d2 ^ d4 ^ d5 ^ d6 ^ d8 ^ d9 ^ d13 ^ d14 ^ d15 ^ d16 ^ d17 ^ d20 ^ d21 ^ d23
D29 = D30* ^ d1 ^ d3 ^ d5 ^ d6 ^ d7 ^ d9 ^ d10 ^ d14 ^ d15 ^ d16 ^ d17 ^ d18 ^ d21 ^ d22 ^ d24
D30 = D29* ^ d3 ^ d5 ^ d6 ^ d8 ^ d9 ^ d10 ^ d11 ^ d13 ^ d15 ^ d19 ^ d22 ^ d23 ^ d24
```

Words 2 and 10 always end in D29 = D30 = 0. A receiver cannot tell the sign of the carrier, so it may
see all bits inverted.

**Every subframe** starts with

| bits | contents |
|---|---|
| 1-8 | preamble 10001011 |
| 9-24 | telemetry message, of no use here |
| 31-47 | TOW count: the time of week at which the *next* subframe starts, in units of 6 s (0 to 100799) |
| 48, 49 | alert and anti-spoof flags |
| 50-52 | subframe number, 1 to 5 |

**Subframe 1: clock**

| field | bits | scale | unit |
|---|---|---|---|
| week number modulo 1024 | 61-70 | 1 | weeks |
| health, 0 = good | 77-82 | | |
| IODC, two most significant bits | 83-84 | | |
| IODC, eight least significant bits | 211-218 | | |
| tgd | 197-204 (signed) | 2^-31 | s |
| toc | 219-234 | 2^4 | s |
| af2 | 241-248 (signed) | 2^-55 | s/s^2 |
| af1 | 249-264 (signed) | 2^-43 | s/s |
| af0 | 271-292 (signed) | 2^-31 | s |

The week number is that of the time at which the subframe is transmitted.

**Subframe 2: orbit**

| field | bits | scale | unit |
|---|---|---|---|
| IODE | 61-68 | | |
| crs | 69-84 (signed) | 2^-5 | m |
| dn | 91-106 (signed) | 2^-43 | semicircles/s |
| m0 | 107-114, 121-144 (signed) | 2^-31 | semicircles |
| cuc | 151-166 (signed) | 2^-29 | rad |
| e | 167-174, 181-204 | 2^-33 | |
| cus | 211-226 (signed) | 2^-29 | rad |
| sqrta | 227-234, 241-264 | 2^-19 | m^0.5 |
| toe | 271-286 | 2^4 | s |

**Subframe 3: orbit**

| field | bits | scale | unit |
|---|---|---|---|
| cic | 61-76 (signed) | 2^-29 | rad |
| omega0 | 77-84, 91-114 (signed) | 2^-31 | semicircles |
| cis | 121-136 (signed) | 2^-29 | rad |
| i0 | 137-144, 151-174 (signed) | 2^-31 | semicircles |
| crc | 181-196 (signed) | 2^-5 | m |
| omega | 197-204, 211-234 (signed) | 2^-31 | semicircles |
| omegadot | 241-264 (signed) | 2^-43 | semicircles/s |
| IODE | 271-278 | | |
| idot | 279-292 (signed) | 2^-43 | semicircles/s |

Fields split over two words have their eight most significant bits in the first. Signed fields are
two's complement. A satellite changes to a new data set from time to time, always between two frames.
The three subframes belong to one data set if both IODEs equal the eight least significant bits of
the IODC.

**Subframe 4, page 18: ionosphere.** The page is recognised by 56 in bits 63-68.

| field | bits | scale | unit |
|---|---|---|---|
| alpha0 | 69-76 (signed) | 2^-30 | s |
| alpha1 | 77-84 (signed) | 2^-27 | s/semicircle |
| alpha2 | 91-98 (signed) | 2^-24 | s/semicircle^2 |
| alpha3 | 99-106 (signed) | 2^-24 | s/semicircle^3 |
| beta0 | 107-114 (signed) | 2^11 | s |
| beta1 | 121-128 (signed) | 2^14 | s/semicircle |
| beta2 | 129-136 (signed) | 2^16 | s/semicircle^2 |
| beta3 | 137-144 (signed) | 2^16 | s/semicircle^3 |

The other pages of subframes 4 and 5 hold almanacs, health summaries and reserved bits.

## 3. Satellite clock and position

Constants: speed of light c = 299792458 m/s, mu = 3.986005e14 m^3/s^2, Earth rotation
we = 7.2921151467e-5 rad/s, F = -4.442807633e-10 s/m^0.5.

With t the GPS time of week at which the signal was transmitted, and every time difference taken into
the range -302400 s to 302400 s by adding or subtracting a week:

```
tk   = t - toe
n    = sqrt(mu) / sqrta^3 + dn
Mk   = m0 + n tk
Mk   = Ek - e sin Ek                               (solve for Ek)
nu   = atan2(sqrt(1 - e^2) sin Ek, cos Ek - e)
phi  = nu + omega
uk   = phi + cus sin 2phi + cuc cos 2phi
rk   = sqrta^2 (1 - e cos Ek) + crs sin 2phi + crc cos 2phi
ik   = i0 + idot tk + cis sin 2phi + cic cos 2phi
Ok   = omega0 + (omegadot - we) tk - we toe
x    = rk cos uk cos Ok - rk sin uk cos ik sin Ok
y    = rk cos uk sin Ok + rk sin uk cos ik cos Ok
z    = rk sin uk sin ik
```

x, y, z are Earth-fixed coordinates at time t. The Earth goes on turning while the signal travels.

The satellite's clock, and with it code, bits and carrier, is ahead of GPS time by

```
dt = af0 + af1 (t - toc) + af2 (t - toc)^2 + F e sqrta sin Ek - tgd
```

## 4. Ionospheric delay

For an antenna at latitude and longitude (phi_u, lam_u) and a satellite at elevation E and azimuth A,
all in semicircles except A in radians, at GPS time of week t:

```
psi   = 0.0137 / (E + 0.11) - 0.022
phi_i = phi_u + psi cos A, limited to -0.416 .. 0.416
lam_i = lam_u + psi sin A / cos(phi_i)
phi_m = phi_i + 0.064 cos(lam_i - 1.617)           (arguments of cos in semicircles)
tl    = 43200 lam_i + t, modulo 86400
F     = 1 + 16 (0.53 - E)^3
PER   = beta0 + beta1 phi_m + beta2 phi_m^2 + beta3 phi_m^3, at least 72000
AMP   = alpha0 + alpha1 phi_m + alpha2 phi_m^2 + alpha3 phi_m^3, at least 0
x     = 2 pi (tl - 50400) / PER
delay = F (5e-9 + AMP (1 - x^2/2 + x^4/24))  if |x| < 1.57, otherwise  F 5e-9      (seconds)
```

The code arrives later by this much, the carrier's phase earlier by as much.
