"""The 14 cases a solution is graded on. dev/check_scenarios.py shows that each can be solved."""

from __future__ import annotations

from sim.capture import Case, Pulses, Radio, Recording, Tone
from sim.lnav import Klobuchar
from sim.motion import Launched, Mounted, Moving, Orbiting, Standing

# 24 bits that start like a subframe, for reserved words of the message
DECOY = {5: 0x8B5A5A, 6: 0x8B5A5A}

_ship = Moving(41.0312, 28.9921, 44.0, speed=8.5, heading=205.0, heading_changes=((7.0, 26.0, -85.0),))
_airliner = Moving(35.2, -118.4, 10700.0, speed=238.0, heading=250.0, climb=4.0, heading_changes=((10.0, 38.0, 55.0),))

HIDDEN = [
    Case(
        "c01_rooftop", 5, week=2410, tow=180017.3728164,
        a=Recording(Standing(19.13340, 72.91330, 58.0), Radio("ci8", 2.6e6, oscillator_ppm=0.7, oscillator_drift=0.002),
                    duration=40.0),
        b=Recording(Standing(19.133416, 72.913322, 59.4), Radio("ci8", 2.4e6, oscillator_ppm=-1.3, oscillator_drift=-0.003),
                    delay=0.571, duration=40.0),
        epochs=(2.7, 11.3041, 19.7, 30.00001, 38.2),
        about="Two antennas on one roof, three metres apart."),
    Case(
        "c02_valley_and_summit", 28, week=2407, tow=411234.6331,
        a=Recording(Standing(46.5190, 7.9750, 612.0), Radio("r1", 40e6 / 7, intermediate_frequency=4.309e6,
                                                            oscillator_ppm=-1.1, tolerance_ppm=3)),
        b=Recording(Standing(46.5475, 7.9853, 3454.0), Radio("ci2", 3.2e6, oscillator_ppm=1.6), delay=-1.204),
        epochs=(3.1, 12.0, 22.6, 31.4, 38.5),
        about="3.3 km apart and 2.8 km above each other: metres of difference in the troposphere. One radio takes "
              "1-bit samples, 5714 2/7 per code period, below the Nyquist rate of its intermediate frequency."),
    Case(
        "c03_equatorial_noon", 4, week=2386, tow=284755.2318,
        a=Recording(Standing(1.2966, 103.7764, 71.0), Radio("ci8", 2.6e6, oscillator_ppm=-0.6)),
        b=Recording(Standing(1.3700, 103.8500, 64.0), Radio("ci8", 2.5e6, oscillator_ppm=1.8, oscillator_drift=0.004),
                    delay=1.377),
        iono=Klobuchar((3.073e-8, 2.235e-8, -1.192e-7, -1.192e-7), (139264.0, 131072.0, -65536.0, -524288.0)),
        epochs=(4.2, 13.2, 21.8, 31.5, 39.9),
        about="11.5 km apart under 10 to 27 m of ionosphere, whose parameters are on the air once."),
    Case(
        "c04_street_canyon", 65, week=2396, tow=320834.1173,
        a=Recording(Standing(22.2795, 114.1625, 188.0), Radio("ci8", 2.6e6, oscillator_ppm=0.9)),
        b=Recording(Standing(22.2819, 114.1588, 24.0), Radio("ci8", 2.6e6, oscillator_ppm=-0.4), delay=0.219,
                    mask_deg=14, reflected={25: 165.07},
                    cn0={11: 50.5, 3: 49.5, 23: 47.0, 2: 33.0, 7: 34.0, 10: 33.5, 15: 33.5, 17: 33.0, 26: 34.0, 25: 40.0}),
        epochs=(3.3, 14.2, 22.9, 34.6, 39.3),
        about="B in a street: three strong satellites, the others 13 to 17 dB weaker, one only as a reflection; "
              "strong ones leak through the codes of others."),
    Case(
        "c05_car_and_base", 4, week=1992, tow=230403.21877,
        a=Recording(Standing(52.3702, 11.0000, 60.0), Radio("ci8", 2.6e6, oscillator_ppm=0.3), duration=51.0),
        b=Recording(Moving(52.3712, 10.9962, 58.0, speed=33.0, heading=95.0, heading_changes=((21.0, 31.0, 38.0),),
                           speed_changes=((38.0, 46.0, -14.0),)),
                    Radio("cu8", 2.048e6, oscillator_ppm=0.61, oscillator_drift=0.004, noise_rms=20), delay=-0.433,
                    duration=51.0, outages=((15.6, 17.8),), lost=((34.6, 131072),)),
        epochs=(3.1, 12.5, 24.0, 31.6, 40.7, 48.4),
        about="A car passes a base station in 2018, through a tunnel and a curve. Its recorder loses exactly 64 code "
              "periods, which no channel notices."),
    Case(
        "c06_airliner", 3, week=2404, tow=502011.44,
        a=Recording(_airliner, Radio("ci2", 3.2e6, oscillator_ppm=-0.9), mask_deg=5, duration=44.0),
        b=Recording(Mounted(_airliner, forward=-31.4, right=0.6, up=3.1), Radio("ci8", 2.4e6, oscillator_ppm=1.2),
                    delay=0.850, mask_deg=5, duration=44.0),
        epochs=(3.3, 13.0, 21.25, 27.9, 41.8),
        about="Two antennas 31.5 m apart on an airliner in a turn at 10.7 km."),
    Case(
        "c07_formation_flight", 1, week=2399, tow=133001.8265,
        a=Recording(Orbiting(518e3, 97.5, 80, 35), Radio("ci8", 3.0e6, oscillator_ppm=-1.4), mask_deg=3, cn0_zenith=46.0,
                    cn0_horizon=40.0),
        b=Recording(Orbiting(518e3, 97.5, 80, 35, ahead=212.0, above=-37.0, aside=58.0),
                    Radio("ci8", 3.0e6, oscillator_ppm=0.8, oscillator_drift=0.003), delay=-0.662, mask_deg=3,
                    cn0_zenith=46.0, cn0_horizon=40.0),
        epochs=(3.0, 11.9, 20.2, 30.6, 38.9),
        about="Two satellites 223 m apart in low Earth orbit: 7.6 km/s, Doppler shifts to 32 kHz, no atmosphere."),
    Case(
        "c08_week_rollover", 5, week=2047, tow=604779.2938,
        a=Recording(Standing(51.4779, -0.0015, 65.0), Radio("ci8", 2.6e6, oscillator_ppm=0.2), duration=45.0),
        b=Recording(Standing(51.4826, -0.0077, 11.0), Radio("cu8", 2.4e6, oscillator_ppm=-38.4, oscillator_drift=0.012,
                                                           tolerance_ppm=50, noise_rms=18, dc_offset=2.6 - 1.7j),
                    delay=1.840, duration=45.0, cn0_zenith=36.0, cn0_horizon=32.5),
        epochs=(4.2, 14.0, 24.6, 33.3, 43.4),
        about="Across the end of GPS week 2047; B is a television dongle, 60 kHz off frequency and under trees."),
    Case(
        "c09_changeover", 3, week=2401, tow=7200 * 31 - 32.63,
        a=Recording(Standing(-33.8568, 151.2153, 22.0), Radio("ci8", 2.4e6, oscillator_ppm=-1.7), duration=46.0),
        b=Recording(Moving(-33.8551, 151.2202, 27.0, speed=7.2, heading=310.0, heading_changes=((5.0, 30.0, 60.0),)),
                    Radio("ci2", 2.6e6, oscillator_ppm=1.0), delay=-0.291, duration=46.0,
                    received=(5, 6, 9, 15, 26, 29, 32)),
        epochs=(3.0, 13.5, 22.5, 31.0, 38.0, 44.0),
        about="A ferry passes the quay while the satellites change to new ephemerides; the recordings end before the "
              "new set is complete. The ferry receives seven satellites, too few to tell the whole cycles at one moment."),
    Case(
        "c10_jammed", 4, week=2391, tow=356682.6174,
        a=Recording(Standing(40.6892, -74.0445, 18.0), Radio("ci8", 2.6e6, oscillator_ppm=0.9, noise_rms=6.0),
                    interference=(Tone(212e3, 21.0, -1700.0),)),
        b=Recording(Standing(40.7003, -74.0130, 31.0), Radio("ci8", 2.6e6, oscillator_ppm=1.9, noise_rms=5.0), delay=0.704,
                    interference=(Pulses(1.13e-3, 1.3e-4, 30.0),)),
        reserved=DECOY,
        epochs=(3.4, 13.6, 22.2, 31.0, 39.9),
        about="A drifting tone 21 dB above the noise at A, radar pulses that saturate the converter at B, and reserved "
              "bits that look like a preamble."),
    Case(
        "c11_indoors", 4, week=2392, tow=61211.4402,
        a=Recording(Standing(12.9716, 77.5946, 934.0), Radio("ci8", 2.6e6, oscillator_ppm=1.1)),
        b=Recording(Standing(12.9739, 77.5921, 917.0), Radio("ci8", 2.6e6, oscillator_ppm=-0.31, oscillator_drift=0.0014,
                                                            tolerance_ppm=0.5), delay=-0.830,
                    cn0_zenith=20.0, cn0_horizon=15.5),
        epochs=(2.9, 11.2, 20.9, 30.3, 38.7),
        about="B inside a building: every satellite between 15.5 and 20 dB-Hz, 25 dB weaker than in the open and too weak "
              "for any tracking loop."),
    Case(
        "c12_ship", 175, week=2406, tow=318650.1207,
        a=Recording(_ship, Radio("ci8", 2.6e6, oscillator_ppm=1.2), mask_deg=5),
        b=Recording(Mounted(_ship, forward=23.7, right=-4.2, up=-2.9), Radio("ci8", 2.5e6, oscillator_ppm=-0.5), delay=0.333,
                    mask_deg=5),
        health={14: 0b111111, 20: 0b011100}, clock_error={14: -900.0, 20: 310.0, 18: 74.0, 32: -260.0},
        epochs=(2.7, 12.0, 20.4, 29.9, 38.8),
        about="Two antennas on a turning ship; two satellites are marked unhealthy, two others are wrong and are not."),
    Case(
        "c13_basement", 2, week=2408, tow=208821.2331,
        a=Recording(Standing(59.9139, 10.7522, 23.0), Radio("ci8", 2.6e6, oscillator_ppm=-0.8, oscillator_drift=0.001),
                    duration=46.0),
        b=Recording(Standing(59.9226, 10.7370, 61.0), Radio("ci2", 2.4e6, oscillator_ppm=0.44, oscillator_drift=-0.0035,
                                                           tolerance_ppm=0.5), delay=1.610, duration=46.0,
                    cn0_zenith=18.5, cn0_horizon=15.0, cn0={10: 38.0}),
        epochs=(4.0, 14.1, 23.0, 33.0, 43.8),
        about="B in a basement 1.3 km away, with one satellite 20 dB stronger than the rest through a window."),
    Case(
        "c14_rocket", 2, week=2409, tow=455547.018,
        a=Recording(Standing(67.8938, 21.1069, 330.0), Radio("ci8", 2.6e6, oscillator_ppm=0.4), duration=46.0),
        b=Recording(Launched(67.8921, 21.1012, 334.0, ignition=17.0, burn=6.4, thrust_g=14.0, tilt=6.0, heading=330.0),
                    Radio("ci8", 2.6e6, oscillator_ppm=-1.9), delay=0.118, duration=46.0, cn0_zenith=47.0, cn0_horizon=41.0),
        epochs=(3.2, 13.8, 17.9, 20.5, 23.9, 34.0, 41.5),
        about="A sounding rocket leaves its rail with 13 g; A watches from the launch site."),
]
