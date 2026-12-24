# centimetre-gps-from-raw-samples

[![CI](https://github.com/ik-786/centimetre-gps-from-raw-samples/actions/workflows/ci.yml/badge.svg)](https://github.com/ik-786/centimetre-gps-from-raw-samples/actions/workflows/ci.yml)
![python](https://img.shields.io/badge/python-3.11-blue) ![format](https://img.shields.io/badge/format-Terminal--Bench%20%2F%20Harbor-lightgrey) ![license](https://img.shields.io/badge/license-MIT-lightgrey)

**Two antennas, two cheap radios, 45 seconds of noise. Where were they, and how did one lie from the other, to two centimetres?**

An agent benchmark task in the [Terminal-Bench](https://www.tbench.ai/) / Harbor format, from signal
processing and satellite geodesy. The agent writes everything between an analogue-to-digital converter
and a surveyor's answer: two complete GPS receivers and the carrier-phase solution that joins them,
with Python and numpy only.

![From raw samples to a vector](docs/overview.svg)

It gets a description of the recordings, the parts of the GPS interface specification a receiver
needs, and two example cases with the right answer. Its program is run on 14 pairs of recordings it has
never seen: on a roof, between a valley and a summit, in a street, inside buildings, on a car in a
tunnel, an airliner in a turn, two satellites in formation and a rocket leaving its rail. Some of the
radios are jammed, some lose samples, and some satellites are wrong. Every vector has to be within 2 cm of
the truth, every position within 10 m, every time within 0.1 microseconds.

**What an agent made of it.** In one run of a frontier model (Opus 5.6, a fresh session with the documents and the
two examples, nothing else) it solved all 14 cases, after three and a half hours. It wrote a GPS signal
simulator of its own to test on 24 more cases, and a program of 3,900 lines. An earlier and easier version of this
task, one antenna and its position to 10 m, had taken the same model 75 minutes. So everything needed is in
the two documents, and what the task measures is whether an agent can carry a long chain of signal processing to
the end when nothing tells it that a hidden case will go wrong.

## Why it is hard

- **Two receivers come before the first number.** Acquisition, tracking, bit and frame synchronisation,
  the navigation message, orbits, clocks and the position solution form one chain. The first number that
  can be compared with anything comes out at its end.
- **And then the code is a hundred times too coarse.** Read in the usual way it places an antenna to a metre. Two centimetres
  need the phase of the carrier, a wave of 19 cm that is counted from an unknown whole number for every
  satellite, and from half a one more, because a carrier loop cannot tell its own sign from the data.
  About a hundred thousand positions within 5 m of the code's answer fit four satellites perfectly. One of
  them fits all.
- **There is no common clock.** The radios start at different times, sample at different rates and are up
  to 38 millionths off frequency. The instant of A's sample first has to be found in B.
- **What textbooks leave out between nearby antennas counts here.** From valley to summit the troposphere
  differs by metres. Over 11.5 km the waves of a satellite are not plane but bent by up to 3 m. And at
  noon on the equator the ionospheres above two antennas that far apart differ by a few centimetres, which
  is enough to make the search for the whole numbers fail.
- **One antenna may hear next to nothing.** Inside a building the satellites are 25 dB weaker than in the
  open, and no tracking loop holds them. The recording alone is useless. But with the message, the orbits
  and the time from the other recording, each satellite can be added up over the whole recording as one
  piece:

  ![A satellite indoors, before and after](docs/indoors.svg)

- **A receiver can be wrong while everything looks healthy.** When a recorder drops a whole number of
  milliseconds, the satellites stay locked and the message goes on. Only the carrier phases jump. Read on
  without noticing, and the vector is metres off:

  ![Satellites tracked without a break across a loss of samples](docs/silent_loss.svg)

- **Satellites lie.** Some are marked unhealthy. Some are marked healthy and are 74 m wrong. One reaches
  one antenna directly and the other only as a reflection. And some do not exist: a strong satellite leaks
  through the codes of others, and the ghost decodes perfectly, parity and all, because it carries the
  strong satellite's message.
- **The examples cover a fraction of it.** Both are outdoors and easy to receive. Whoever wants to know
  whether a program survives a jammer, a rocket, a basement or the end of a GPS week has to write a GPS
  signal simulator first, with carrier phases right to a hundredth of a wavelength, and has to think of
  testing it.

## The cases

| case | radio of A, of B | distance | what happens | reference: worst vector |
|---|---|---|---|---|
| `c01_rooftop` | 8-bit 2.6 MHz, 8-bit 2.4 MHz | 3.2 m | open sky | 2.4 mm |
| `c02_valley_and_summit` | 1-bit real 5.714 MHz, 2-bit 3.2 MHz | 4.3 km | 2.8 km of height between them; an intermediate frequency above Nyquist, 5714 2/7 samples per code period | 2.9 mm |
| `c03_equatorial_noon` | 8-bit 2.6 MHz, 8-bit 2.5 MHz | 11.5 km | 10 to 27 m of ionosphere, with its parameters on the air once | 1.6 mm |
| `c04_street_canyon` | 8-bit 2.6 MHz, 8-bit 2.6 MHz | 493 m | B in a street: three strong satellites, the others 13 to 17 dB weaker, one only as a reflection; ghosts | 4.7 mm |
| `c05_car_and_base` | 8-bit 2.6 MHz, unsigned 8-bit 2.048 MHz | 0.2 to 1.5 km | a tunnel, a curve and a loss of exactly 64 code periods that no channel notices; year 2018, one week rollover ago | 4.4 mm |
| `c06_airliner` | 2-bit 3.2 MHz, 8-bit 2.4 MHz | 31.6 m | 238 m/s in a turn at 10.7 km | 2.3 mm |
| `c07_formation_flight` | 8-bit 3 MHz, 8-bit 3 MHz | 223 m | two satellites in low Earth orbit, 7.6 km/s, Doppler shifts to 32 kHz | 1.5 mm |
| `c08_week_rollover` | 8-bit 2.6 MHz, unsigned 8-bit 2.4 MHz | 680 m | week 2047 ends; B is a television dongle 60 kHz off frequency, under trees | 3.1 mm |
| `c09_changeover` | 8-bit 2.4 MHz, 2-bit 2.6 MHz | 443 to 609 m | a ferry; new ephemerides start, and the recordings end before they are complete | 2.2 mm |
| `c10_jammed` | 8-bit 2.6 MHz, 8-bit 2.6 MHz | 2.9 km | a drifting tone 21 dB above the noise at A, radar pulses at B, reserved bits that imitate a preamble | 2.1 mm |
| `c11_indoors` | 8-bit 2.6 MHz, 8-bit 2.6 MHz | 372 m | B inside a building, every satellite between 15.5 and 20 dB-Hz | 0.8 mm |
| `c12_ship` | 8-bit 2.6 MHz, 8-bit 2.5 MHz | 24.2 m | a ship turns; two satellites are marked unhealthy, two others are wrong and are not | 2.2 mm |
| `c13_basement` | 8-bit 2.6 MHz, 2-bit 2.4 MHz | 1.3 km | 15 to 18.5 dB-Hz, and one satellite 20 dB stronger through a window | 2.7 mm |
| `c14_rocket` | 8-bit 2.6 MHz, 8-bit 2.6 MHz | 0.3 to 15.7 km | a rocket leaves its rail with 13 g | 1.5 mm |

The last column is the largest error of any fix in two runs with different noise; 20 mm are allowed.

## How it is graded

![How the task is graded](docs/grading.svg)

[`tests/test_outputs.py`](tests/test_outputs.py) simulates each case
([`tests/scenarios.py`](tests/scenarios.py), [`tests/sim/`](tests/sim)), runs `/app/baseline.py` on the
samples through [`tests/sandbox.py`](tests/sandbox.py), which lets it read the two recordings and nothing
else, and compares the fixes with the simulated antennas ([`tests/check.py`](tests/check.py)).

## Can the answer key be trusted?

The truth is an input of the simulation, so it is exact. What could be wrong is the simulation, and at
the level of a centimetre a lot can be. Three checks, all in CI, guard against that:

- **Independent software.** [`dev/cross_check.py`](dev/cross_check.py) feeds the recordings to
  [GNSS-SDR](https://gnss-sdr.org), which has its own tracking and its own message decoder, and its
  observations to [RTKLIB](https://github.com/tomojitakasu/RTKLIB), which resolves the whole cycles and computes the
  vector for every second with its own models:

  | case, continued to 100 s | distance | whole cycles found in | median error of the vector |
  |---|---|---|---|
  | `c01_rooftop` | 3.2 m | 64 of 69 s | 2.6 mm |
  | `c09_changeover`, a moving ferry | 0.4 to 1.0 km | 47 of 48 s | 2.3 mm |
  | `c03_equatorial_noon`, at night | 11.5 km | 32 of 54 s | 6.3 mm |

  RTKLIB takes the ionosphere to be the same at nearby antennas, which is why the third runs at night. The
  little that is left then makes the vector 0.45 millionths too short, 5 of the 6.3 mm. At noon RTKLIB does
  not find the whole cycles. GNSS-SDR works in threads, so its runs differ a little; the table has typical
  values of 20 runs. In two of nine runs of the third case RTKLIB also took a wrong set of whole cycles at
  least once and was 3 to 4 m off there, which the median does not show.

- **The documents.** [`dev/check_docs.py`](dev/check_docs.py) reads all 1085 message fields of a
  simulated constellation at the bit positions the agent's document gives, and evaluates the parity
  equations and code tables written there, so a misprint cannot make the task unfair.
- **Solvability.** [`dev/check_scenarios.py`](dev/check_scenarios.py) shows for every case that it contains
  enough complete ephemerides, that the time can be read on both sides of every loss, that geometry and
  signal strength allow a vector five times better than required, that leaving out the faulty satellites is
  the only choice that explains the code, and that no wrong set of whole cycles comes near to explaining
  the phases.

## Validation

The reference solution passes every case, also with other noise ([`dev/accuracy.py`](dev/accuracy.py)): 28 of 28 runs.
Its worst vector is 4.7 mm off, its worst position 1.8 m, its worst time 3 ns.

35 wrong programs, each the reference with one edit
([`validation/wrong_solutions.py`](validation/wrong_solutions.py)), all fail:

| program | what it gets wrong | cases it fails |
|---|---|---|
| `oscillator_error_ignored` | Searches the Doppler shifts that satellites can have, not the shift of a cheap oscillator. | c08 |
| `search_for_ground_users` | Searches the Doppler shifts an antenna on the ground sees, up to 6 kHz. | c07 |
| `short_search` | Adds up 10 ms in the search, enough for satellites in the open. | c04 c08 |
| `tone_kept` | Does not remove the interfering tone. | c10 |
| `pulses_kept` | Does not blank the radar pulses. | c10 |
| `whole_samples_per_code` | Assumes that a code period is a whole number of samples. | c02 |
| `folded_spectrum` | Moves an undersampled intermediate frequency into the first Nyquist zone and forgets that this turns the spectrum around, so Doppler shifts change sign. | c02 |
| `slow_carrier_loop` | Corrects the carrier loop once per bit, which no satellite, ship or aircraft minds, but a rocket does. | c14 |
| `indoors_without_help` | Processes each recording by itself, also the one from inside a building. | c11 c13 |
| `silent_loss_missed` | Trusts a channel that stays locked: does not notice lost samples that keep the code phase. | c05 |
| `preamble_without_parity` | Takes the first preamble that repeats after 300 bits for the start of a subframe, without checking parity. | c10 |
| `data_sets_mixed` | Combines the latest subframes 1, 2 and 3 without comparing their issue of data. | c09 |
| `week_of_present_era` | Adds 2048 to the broadcast week number, right for 2019 to 2038 only. | c05 |
| `week_not_carried` | Uses the broadcast week number for every fix, also for those on the other side of the end of the week. | c08 |
| `half_week_ignored` | Subtracts times of week without wrapping the difference at the end of the week. | c08 |
| `epoch_on_whole_milliseconds` | Computes the fix at the nearest whole millisecond instead of at the requested sample. | c01 |
| `satellite_at_reception` | Puts the satellites where they are when the signal arrives, not where they were when it left. | all |
| `earth_rotation_ignored` | Ignores that the Earth turns while the signal travels. | all |
| `relativity_ignored` | Leaves the relativistic term out of the satellite clocks. | c02 c03 c04 c05 c07 c08 c10 c12 c13 c14 |
| `health_ignored` | Uses satellites that are marked unhealthy. | c12 |
| `every_satellite_trusted` | Uses every healthy satellite, whether it agrees with the others or not. | c04 c12 |
| `one_bad_satellite_at_most` | Looks for one faulty satellite only. | c12 |
| `ghosts_kept` | Accepts satellites that are only the leakage of a strong one through another code. | c04 |
| `troposphere_ignored` | Leaves out the tropospheric delay. | c01 c02 c03 c04 c08 c10 c11 c12 c13 c14 |
| `troposphere_at_sea_level` | Takes the tropospheric delay at sea level for both antennas. | c02 c04 c06 c08 c13 c14 |
| `ionosphere_parameters_unread` | Does not read the ionospheric parameters in subframe 4. | c03 |
| `ionosphere_delays_the_carrier` | Lets the ionosphere delay the carrier as it delays the code. | c03 |
| `ionosphere_cancels` | Takes the ionosphere to be the same at both antennas, as usual for short baselines. | c03 |
| `positions_subtracted` | Subtracts the two positions and does not use the carrier phase. | all |
| `half_cycle_ignored` | Forgets that a carrier loop may lock half a cycle off, which turns all bits of the message around. | all |
| `cycles_rounded` | Rounds the phase differences at the positions from the code instead of searching for a set that fits. | all |
| `cycles_from_one_moment` | Decides on the whole numbers from the phases of a single moment. | c09 c11 c13 |
| `cycles_survive_a_loss` | Assumes that the whole numbers of wavelengths stay the same through a tunnel or a loss of samples. | c05 |
| `plane_waves` | Treats the satellites as infinitely far away and the atmosphere as equal at both antennas. | c02 c03 c04 c05 c08 c10 c13 c14 |
| `reflection_in_the_phases` | Leaves a satellite that arrives as a reflection out of the position, but not out of the phase differences. | c04 |

CI rebuilds this table, one machine per case, and fails if the reference fails anything or a wrong
program passes everything.

## The reference solution

[`solution/baseline.py`](solution/baseline.py), about 1,200 lines of Python and numpy, takes two to
four minutes per case:

- **Samples**: pulses are blanked in time, spectral lines are cut out in frequency. GPS lies far below
  the noise, so whatever sticks out is not GPS.
- **Search**: a quick look over every frequency the oscillator and an orbit allow finds the strong
  satellites; their common offset narrows the search for the weak ones, which adds up 300 ms.
- **Tracking**: 20 ms coherent integration, a third-order carrier loop that runs five times per bit for
  strong satellites, which follows a rocket, and once for weak ones; the code is steered by the carrier.
- **Losses of samples**: an instant at which the carrier phases of all satellites jump at once. Each stretch
  between two breaks gets its time from its own subframes and has its own whole numbers.
- **Message**: a subframe counts if parity, the time of week and the subframe number agree; an ephemeris
  counts if its three parts carry the same issue of data. The preamble also tells whether the carrier loop
  sits half a cycle off.
- **Positions**: the code measurements of the surrounding seconds are carried to the requested sample along
  the carrier phase and averaged. The solution leaves out the smallest set of satellites that makes the
  rest agree, and knows ghosts by their second-hand message.
- **Indoors**: the oscillator's offset by a vote of the highest satellites, the time by sliding A's bits
  along the strongest, the drift by following one of them second by second; then all satellites are
  correlated over the whole recording with everything known taken out.
- **The vector**: the phases of both antennas at one instant, minus what the two fixes explain, leave whole
  numbers plus a small shift. Whole numbers for three satellites, relative to a fourth, make a candidate;
  all candidates within reach are judged by the other satellites and by the same satellites at other
  moments, for which antennas that stand still share one shift. The vector follows in two steps, because a
  few metres of height already matter to the troposphere.

## Layout

```text
instruction.md                  the task statement the agent sees
task.toml                       metadata and limits
environment/Dockerfile          python:3.11-slim with numpy; simulates the two examples in a first stage
environment/app/docs/SPEC.md    recordings, output, accuracy
environment/app/docs/L1CA.md    codes, message, orbits, ionosphere
environment/build/              example cases and a copy of the simulator (not in the final image)
solution/baseline.py            reference solution (oracle)
tests/test_outputs.py           simulates, runs and compares
tests/scenarios.py              the 14 hidden cases
tests/sim/                      signal simulator: codes, message, orbits, motion, radios
tests/check.py                  tolerances
tests/sandbox.py                the recordings, the standard library and numpy, nothing else
validation/wrong_solutions.py   the wrong programs, as exact edits of the reference
dev/                            cross-check with GNSS-SDR and RTKLIB, checks of documents and cases, accuracy, figures
scripts/run_local.py            runs the task and the matrix without Docker
```

## Running it

With Docker:

```bash
docker build -t task-env environment
# reference solution, expect 1 (about half an hour)
docker run --rm -v "$PWD/tests:/tests" -v "$PWD/solution:/solution" task-env \
  bash -c "bash /solution/solve.sh && bash /tests/test.sh; cat /logs/verifier/reward.txt"
# no program, expect 0
docker run --rm -v "$PWD/tests:/tests" task-env bash -c "bash /tests/test.sh; cat /logs/verifier/reward.txt"
```

Without Docker (Python 3.11, numpy and pytest), from the repository root:

```bash
python scripts/run_local.py --oracle
python scripts/run_local.py --solution my_program.py
python scripts/run_local.py --matrix --cases c05           # which mistakes does this case catch?
python environment/build/make_examples.py /tmp/examples    # the two cases the agent gets
python solution/baseline.py /tmp/examples/boat fixes.json
```

## Notes

- The hidden cases and the reference are public in this repository, so the task suits demonstration and
  agent development, not contamination-free evaluation. For a private benchmark, change the seeds, places
  and times in `tests/scenarios.py`; `dev/check_scenarios.py` tells whether the new cases are fair.
- Left out because their truth would be debatable: multipath on otherwise good signals, ephemeris errors,
  the phase patterns of real antennas, filters of the front end, spoofing. Without a filter the edges of the
  chips are sharper than in a real radio. The agent mentioned above noticed and timed single edges, which
  gave it the positions to a few centimetres from the code alone.

## Related

- [satellite-orbit-determination](https://github.com/ik-786/satellite-orbit-determination): the
  opposite problem, finding a satellite's orbit from ground stations.
- [spice-transient-solver](https://github.com/ik-786/spice-transient-solver): a SPICE transient
  simulator graded against ngspice.
- [comtrade-fault-location](https://github.com/ik-786/comtrade-fault-location): find a transmission
  line fault from a COMTRADE disturbance record.

## License

MIT
