# Recordings and fixes

## 1. A case

A case is a directory with two recordings, `a.json` and `a.bin` of antenna A, `b.json` and `b.bin` of
antenna B.

```json
{
  "file": "a.bin",
  "sample_format": "ci8",
  "samples": 104000000,
  "sample_rate_hz": 2600000.0,
  "intermediate_frequency_hz": 0.0,
  "oscillator_tolerance_ppm": 2.0,
  "date": "2026-03-17",
  "epochs": [6760000, 31230420, 55380000, 78000000, 98540000]
}
```

| field | meaning |
|---|---|
| `sample_format` | how the samples are stored, see below |
| `samples` | number of samples in the file, counted from 0 |
| `sample_rate_hz` | nominal sampling rate |
| `intermediate_frequency_hz` | nominal frequency at which the GPS L1 carrier (1575.42 MHz) appears in the samples |
| `oscillator_tolerance_ppm` | largest frequency error of the radio's oscillator, in parts per million |
| `date` | UTC date of the recording, correct to within a day |
| `epochs` | only in `a.json`: sample numbers of recording A for which a fix is wanted |

| format | contents |
|---|---|
| `ci8` | complex samples, two bytes each: I then Q, signed 8-bit |
| `cu8` | complex samples, two bytes each: I then Q, unsigned 8-bit; the value is the byte minus 127.5 |
| `ci2` | complex samples, two per byte. From the most significant bit: I and Q of the first sample, I and Q of the second, 2 bits each: 00 = +1, 01 = +3, 10 = -1, 11 = -3 |
| `r1` | real samples, eight per byte, first sample in the most significant bit: 1 = +1, 0 = -1 |

Recordings are 40 to 55 seconds long and up to 270 MB in size. The two recordings of a case start within
two seconds of each other. The antennas are never more than 25 km apart.

## 2. The radios

A radio mixes the antenna signal down by 1575.42 MHz minus its intermediate frequency and samples the
result. Complex recordings hold the band around the intermediate frequency with its spectrum the right
way round. A real recording may be sampled at less than twice its intermediate frequency.

One oscillator drives both the mixer and the converter, so the true mixing frequency and the true
sampling rate differ from the nominal ones by the same factor. The oscillator is off by a constant of up
to `oscillator_tolerance_ppm` and drifts at a constant rate of up to a hundredth of that per second, but
never by more than 0.02 ppm per second. All satellites pass through the same mixer.

## 3. What to expect

The recordings were made by different people with whatever they had, and not always well. Antennas stand
still, drive, sail, fly in a turn, leave the ground on a rocket with up to 15 g, or circle the Earth in low
orbit. Satellites are received with 31 to 51 dB-Hz. There is an exception: antenna B may be inside a
building, where most satellites are left with 15 to 20 dB-Hz. In these cases both antennas stand still,
less than 2 km apart, and A is in the open.

Some recordings contain interference, a slowly drifting tone or short strong pulses. Tunnels cut off all
satellites for seconds. A recorder that cannot keep up drops samples, any number of them, and leaves no
mark in the file: sample numbers count what is in the file.

Some satellites are marked unhealthy and must not be used. Up to two in a case are marked healthy
although their signal arrives with a constant wrong delay of 50 m or more, at both antennas because of a
faulty clock, or at one because only a reflection reaches it.

At least seven good satellites are received by both antennas. Each of them transmits a complete set of
ephemerides during at least one of the recordings. No epoch is closer than two seconds to the beginning
of a recording, to a tunnel or to a loss of samples, and between any two of these with an epoch in between
at least one complete subframe is received.

## 4. The output

`OUTPUT.json` holds one fix for every entry of `epochs`:

```json
{
  "fixes": [
    {
      "sample": 6760000,
      "gps_week": 2412,
      "gps_tow": 374411.041702,
      "position_a_m": [4920442.86, -791074.03, 3967776.41],
      "baseline_m": [-27.1234, 46.8371, 35.2210]
    }
  ]
}
```

- `gps_week`, `gps_tow`: GPS time of the instant at which the sample was taken: the full week number
  counted from 6 January 1980 (not reduced modulo 1024) and the seconds since the start of that week,
  0 <= tow < 604800.
- `position_a_m`: position of antenna A at that instant in WGS 84 Earth-fixed coordinates (metres).
- `baseline_m`: position of antenna B at the same instant minus the position of antenna A, along the
  same axes (metres).

## 5. Delays

Besides the light time, a signal is delayed by

- the troposphere: `2.47 m * exp(-0.133 h) / (sin(E) + 0.0121)`, with the antenna's height `h` above the
  ellipsoid in kilometres and the satellite's elevation `E`; nothing above 50 km;
- the ionosphere, as given by the model in `L1CA.md` with the parameters the satellites transmit. It
  delays the code and advances the carrier. Recordings that do not contain these parameters were made at
  times when the model gives its night value, 5 ns times the obliquity factor. Nothing above 100 km.

Orbits and clocks of the good satellites agree with their ephemerides to better than 0.2 m. The carrier
of a satellite is exactly 1540 cycles per chip of its code. There is no other effect on code or carrier than
receiver noise.

## 6. Grading

The program is run on 14 cases, each in a fresh process. A case passes if every fix has

- the exact week and the time of week within 0.1 microseconds,
- the position of A within 10 m (distance in three dimensions),
- the baseline within 2 cm (distance in three dimensions).

All cases must pass. The program has 15 minutes per case on one core of an ordinary server and 4 GB of
memory. It may import only the standard library and numpy, may not start other processes and reads
nothing but the case it is given.
