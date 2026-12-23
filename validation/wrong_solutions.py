"""Plausible but wrong programs, each one edit away from the reference solution.

Each is what a competent implementation looks like when it misses one property
of the signal, the message, the radios, the recordings or the carrier phase.
scripts/run_local.py builds every variant from solution/baseline.py and
requires it to fail.
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class Wrong:
    name: str
    fixed: str
    broken: str
    what: str


WRONG = [
    # --- radio and signal processing
    Wrong("oscillator_error_ignored",
          'tolerance = float(cap.meta["oscillator_tolerance_ppm"]) * 1e-6 * F_L1',
          "tolerance = 0.0",
          "Searches the Doppler shifts that satellites can have, not the shift of a cheap oscillator."),
    Wrong("search_for_ground_users",
          "best(missing, 0.0, tolerance + 50e3)", "best(missing, 0.0, tolerance + 6e3)",
          "Searches the Doppler shifts an antenna on the ground sees, up to 6 kHz."),
    Wrong("short_search",
          "SEARCH_MS = 300", "SEARCH_MS = 10",
          "Adds up 10 ms in the search, enough for satellites in the open."),
    Wrong("tone_kept",
          "        x = self._notch(x)\n", "",
          "Does not remove the interfering tone."),
    Wrong("pulses_kept",
          "            x = self._blank(x)\n", "            pass\n",
          "Does not blank the radar pulses."),
    Wrong("whole_samples_per_code",
          "per_sample = CHIP_RATE / fs * (1 + f_mid / F_L1)",
          "per_sample = 1023 / round(fs / 1000) * (1 + f_mid / F_L1)",
          "Assumes that a code period is a whole number of samples."),
    Wrong("folded_spectrum",
          'self.f_if = float(self.meta["intermediate_frequency_hz"])',
          'self.f_if = (lambda f, fs: fs - f if f > fs / 2 else f)(float(self.meta["intermediate_frequency_hz"]), self.fs)',
          "Moves an undersampled intermediate frequency into the first Nyquist zone and forgets that this turns "
          "the spectrum around, so Doppler shifts change sign."),
    Wrong("slow_carrier_loop",
          "5 if strong and not settling else 1", "1",
          "Corrects the carrier loop once per bit, which no satellite, ship or aircraft minds, but a rocket does."),
    Wrong("indoors_without_help",
          "if len({s.prn for s in b.stretches} & set(self.ephemerides)) < 5:", "if False:",
          "Processes each recording by itself, also the one from inside a building."),
    # --- time and message
    Wrong("silent_loss_missed",
          "cuts = breaks(channels)", "cuts = []",
          "Trusts a channel that stays locked: does not notice lost samples that keep the code phase."),
    Wrong("preamble_without_parity",
          """            if words[0] is None or words[1] is None or bits[58] or bits[59]:
                continue
            count, number = words[1] >> 7, words[1] >> 2 & 7
            start = (count - 1) % (WEEK // 6)
            if count >= WEEK // 6 or start % 5 + 1 != number:
                continue
""",
          """            again = raw[b + 300:b + 308]
            if again.size == 8 and ((again ^ again[0] ^ 1) != PREAMBLE).any():
                continue
            count = int("".join(map(str, bits[30:47] ^ bits[29])), 2)
            number = int("".join(map(str, bits[49:52] ^ bits[29])), 2)
            start = (count - 1) % (WEEK // 6)
            if votes and (6000 * start - 20 * b) % (WEEK * 1000) not in votes:
                continue
""",
          "Takes the first preamble that repeats after 300 bits for the start of a subframe, without checking parity."),
    Wrong("data_sets_mixed",
          "issue = field(words, {1: 211, 2: 61, 3: 271}[number], 8)", "issue = 0",
          "Combines the latest subframes 1, 2 and 3 without comparing their issue of data."),
    Wrong("week_of_present_era",
          "return week + 1024 * round((about - week) / 1024), float(sent)", "return week + 2048, float(sent)",
          "Adds 2048 to the broadcast week number, right for 2019 to 2038 only."),
    Wrong("week_not_carried",
          "absolute = week * WEEK + reference + half_week(t - reference)", "absolute = week * WEEK + t % WEEK",
          "Uses the broadcast week number for every fix, also for those on the other side of the end of the week."),
    Wrong("half_week_ignored",
          "return (t + WEEK / 2) % WEEK - WEEK / 2", "return t",
          "Subtracts times of week without wrapping the difference at the end of the week."),
    # --- positions
    Wrong("epoch_on_whole_milliseconds",
          "(r, t, _), vector = pair.baseline(m)",
          "(r, t, _), vector = pair.baseline(round(round(m / pair.a.cap.fs * 1e3) * 1e-3 * pair.a.cap.fs))",
          "Computes the fix at the nearest whole millisecond instead of at the requested sample."),
    Wrong("satellite_at_reception",
          "s, clock = satellite(eph, t - flight)", "s, clock = satellite(eph, t)",
          "Puts the satellites where they are when the signal arrives, not where they were when it left."),
    Wrong("earth_rotation_ignored",
          "    return np.array([np.cos(angle) * s[0] + np.sin(angle) * s[1], np.cos(angle) * s[1] - np.sin(angle) * s[0], s[2]])",
          "    return s",
          "Ignores that the Earth turns while the signal travels."),
    Wrong("relativity_ignored",
          ' + F_REL * eph["e"] * eph["sqrta"] * np.sin(e)\n', "\n",
          "Leaves the relativistic term out of the satellite clocks."),
    Wrong("health_ignored",
          'if e["health"] == 0}', "}",
          "Uses satellites that are marked unhealthy."),
    Wrong("every_satellite_trusted",
          "limit = 9.0", "limit = np.inf",
          "Uses every healthy satellite, whether it agrees with the others or not."),
    Wrong("one_bad_satellite_at_most",
          "if best[0] < limit or out == 3:", "if best[0] < limit or out == 1:",
          "Looks for one faulty satellite only."),
    Wrong("ghosts_kept",
          "        self._drop_ghosts()\n", "",
          "Accepts satellites that are only the leakage of a strong one through another code."),
    # --- delays
    Wrong("troposphere_ignored",
          "dry = np.where(h < 50e3, 2.47 * ", "dry = np.where(h < 50e3, 0.0 * ",
          "Leaves out the tropospheric delay."),
    Wrong("troposphere_at_sea_level",
          "np.exp(-0.133e-3 * np.clip(h, -1e3, 50e3))", "1.0",
          "Takes the tropospheric delay at sea level for both antennas."),
    Wrong("ionosphere_parameters_unread",
          "elif number == 4 and field(words, 63, 6) == 56:", "elif False:",
          "Does not read the ionospheric parameters in subframe 4."),
    Wrong("ionosphere_delays_the_carrier",
          "return clocked + ion, clocked - ion, (sat - r) / distance", "return clocked + ion, clocked + ion, (sat - r) / distance",
          "Lets the ionosphere delay the carrier as it delays the code."),
    Wrong("ionosphere_cancels",
          "return clocked + ion, clocked - ion, (sat - r) / distance", "return clocked + ion, clocked, (sat - r) / distance",
          "Takes the ionosphere to be the same at both antennas, as usual for short baselines."),
    # --- carrier phase
    Wrong("positions_subtracted",
          "        for _ in range(2):\n            y, g =", "        for _ in range(0):\n            y, g =",
          "Subtracts the two positions and does not use the carrier phase."),
    Wrong("half_cycle_ignored",
          "phase + 0.5 * self.inverted(m)", "phase",
          "Forgets that a carrier loop may lock half a cycle off, which turns all bits of the message around."),
    Wrong("cycles_rounded",
          "    return full[np.argmin(misfit)]", "    return np.rint(y[0] - y[0, ref])",
          "Rounds the phase differences at the positions from the code instead of searching for a set that fits."),
    Wrong("cycles_from_one_moment",
          "for k in range(-50, 51, 2) if self.b.still else range(-20, 21):", "for k in ():",
          "Decides on the whole numbers from the phases of a single moment."),
    Wrong("cycles_survive_a_loss",
          "if other and all(other[i][2].get(p, (0,) * 4)[3] == here[2][p][3] for i, here in enumerate((a, b)) for p in prns):",
          "if other and all(p in other[0][2] and p in other[1][2] for p in prns):",
          "Assumes that the whole numbers of wavelengths stay the same through a tunnel or a loss of samples."),
    Wrong("plane_waves",
          "        _, way_b, u = way(eph, b[0][:, None], b[1], self.iono)\n",
          "        _, way_b, u = way(eph, a[0][:, None], b[1], self.iono)\n"
          "        way_b = way_b - (b[0] - a[0]) @ u\n",
          "Treats the satellites as infinitely far away and the atmosphere as equal at both antennas."),
    Wrong("reflection_in_the_phases",
          "return r, t, {p: read[p] for p in chosen}", "return r, t, read",
          "Leaves a satellite that arrives as a reflection out of the position, but not out of the phase differences."),
]


def apply(source: str, wrong: list[Wrong]) -> str:
    """The reference solution with the given mistakes made. Every edit must match exactly once."""
    for w in wrong:
        if source.count(w.fixed) != 1:
            raise ValueError(f"{w.name}: expected exactly one match in the reference solution, found {source.count(w.fixed)}")
        source = source.replace(w.fixed, w.broken)
    return source
