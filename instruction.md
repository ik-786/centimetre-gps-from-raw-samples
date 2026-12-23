# Measure the vector between two GPS antennas from raw radio samples

Two GPS antennas, A and B, were recorded at the same time, each by its own radio. The radios are cheap
and know nothing of each other. All that is left are the two files with about 45 seconds of raw samples
from their analogue-to-digital converters. Nobody wrote down where the antennas were.

Write `/app/baseline.py`, a program that finds out:

```
python /app/baseline.py CASE_DIR OUTPUT.json
```

For each requested sample of recording A it must give the GPS time at which the sample was taken, the
position of antenna A at that instant to 10 metres, and the vector from antenna A to antenna B at that
instant to 2 centimetres.

- `/app/docs/SPEC.md` describes the recordings, the output and the accuracy required.
- `/app/docs/L1CA.md` has the parts of the GPS interface specification a receiver needs: codes,
  navigation message, orbit computation.
- `/app/examples` has two cases, each with the correct output in `expected.json`.

Your program will be run on 14 other cases, made with different radios in different places: on roofs, in
streets and buildings, on cars, ships and aircraft, on a rocket and in orbit. Every requested fix in
every case has to be right.

Use a single file, the Python 3.11 standard library and numpy only.
