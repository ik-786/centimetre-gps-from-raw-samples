"""Where the antennas are: standing, driving, flying, launched, in orbit, or mounted on something that is.

A path maps seconds since the first sample of recording A to Earth-fixed
position and velocity (3, n). Paths are smooth, so ranges have no steps.
"""

from __future__ import annotations

import numpy as np

from .orbit import MU, OMEGA_E

A = 6378137.0
FLATTENING = 1 / 298.257223563
E2 = FLATTENING * (2 - FLATTENING)
J2 = 1.08262668e-3
BEFORE = 10.0  # paths start this many seconds before the first sample of recording A


def to_ecef(lat: float, lon: float, h: float) -> np.ndarray:
    """WGS 84 latitude and longitude (rad) and ellipsoidal height (m) to Earth-fixed coordinates."""
    n = A / np.sqrt(1 - E2 * np.sin(lat)**2)
    return np.array([(n + h) * np.cos(lat) * np.cos(lon), (n + h) * np.cos(lat) * np.sin(lon),
                     (n * (1 - E2) + h) * np.sin(lat)])


def to_geodetic(r):
    """Earth-fixed coordinates (3, n) to latitude, longitude (rad) and height (m)."""
    x, y, z = r
    p = np.hypot(x, y)
    lat = np.arctan2(z, p * (1 - E2))
    for _ in range(8):
        n = A / np.sqrt(1 - E2 * np.sin(lat)**2)
        h = p * np.cos(lat) + z * np.sin(lat) - A**2 / n
        lat = np.arctan2(z, p * (1 - E2 * n / (n + h)))
    return lat, np.arctan2(y, x), h


def enu_axes(lat: float, lon: float) -> np.ndarray:
    """Rows are the east, north and up directions."""
    return np.array([[-np.sin(lon), np.cos(lon), 0.0],
                     [-np.sin(lat) * np.cos(lon), -np.sin(lat) * np.sin(lon), np.cos(lat)],
                     [np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)]])


class _Sampled:
    """Cubic Hermite interpolation of a finely sampled path."""

    def __init__(self, step: float, r: np.ndarray, v: np.ndarray, acc: np.ndarray):
        self.step, self.r, self.v, self.acc = step, r, v, acc

    @staticmethod
    def _hermite(y, dy, h, i, x):
        a, b, da, db = y[:, i], y[:, i + 1], dy[:, i] * h, dy[:, i + 1] * h
        return a + x * (da + x * (3 * (b - a) - 2 * da - db + x * (2 * (a - b) + da + db)))

    def at(self, t):
        t = np.atleast_1d(np.asarray(t, float)) + BEFORE
        i = np.clip((t / self.step).astype(int), 0, self.r.shape[1] - 2)
        x = t / self.step - i
        return self._hermite(self.r, self.v, self.step, i, x), self._hermite(self.v, self.acc, self.step, i, x)


class Standing:
    def __init__(self, lat_deg: float, lon_deg: float, h: float):
        self.r = to_ecef(np.radians(lat_deg), np.radians(lon_deg), h)

    def at(self, t):
        n = np.size(t)
        return np.repeat(self.r[:, None], n, 1), np.zeros((3, n))


def _smoothstep(x):
    x = np.clip(x, 0, 1)
    return x**3 * (10 - 15 * x + 6 * x * x)


class Moving(_Sampled):
    """A vehicle that starts at a place with a speed (m/s), heading (deg) and climb rate (m/s).

    Each of the three can change: (start s, end s, amount) is added smoothly
    over that time. The path is laid out on the plane that touches the
    ellipsoid at the starting point.
    """

    def __init__(self, lat_deg: float, lon_deg: float, h: float, speed: float, heading: float, climb: float = 0.0,
                 speed_changes=(), heading_changes=(), climb_changes=(), duration: float = 80.0):
        step = 0.01
        fine = np.arange(0, duration + BEFORE, step / 2) - BEFORE

        def profile(value, changes):
            out = np.full(fine.size, float(value))
            for t0, t1, amount in changes:
                out += amount * _smoothstep((fine - t0) / (t1 - t0))
            return out

        psi = np.radians(profile(heading, heading_changes))
        v = profile(speed, speed_changes)
        vel = np.array([v * np.sin(psi), v * np.cos(psi), profile(climb, climb_changes)])
        simpson = (vel[:, :-2:2] + 4 * vel[:, 1:-1:2] + vel[:, 2::2]) * step / 6
        pos = np.concatenate([np.zeros((3, 1)), np.cumsum(simpson, 1)], 1)
        n = pos.shape[1]
        acc = np.gradient(vel, step / 2, axis=1)[:, ::2][:, :n]
        lat, lon = np.radians(lat_deg), np.radians(lon_deg)
        self.axes = enu_axes(lat, lon).T
        self.heading = psi[::2][:n]
        self.turn = np.gradient(psi, step / 2)[::2][:n]
        super().__init__(step, to_ecef(lat, lon, h)[:, None] + self.axes @ pos, self.axes @ vel[:, ::2][:, :n],
                         self.axes @ acc)


class Mounted(_Sampled):
    """A second antenna on a vehicle, at a fixed place forward, right and up of the first."""

    def __init__(self, vehicle: Moving, forward: float, right: float, up: float):
        psi, rate = vehicle.heading, vehicle.turn
        s, c, zero = np.sin(psi), np.cos(psi), np.zeros_like(psi)
        ahead, aside = np.array([s, c, zero]), np.array([c, -s, zero])  # east, north, up
        arm = forward * ahead + right * aside + np.array([zero, zero, zero + up])
        swing = rate * (forward * aside - right * ahead)
        push = np.gradient(swing, vehicle.step, axis=1)
        super().__init__(vehicle.step, vehicle.r + vehicle.axes @ arm, vehicle.v + vehicle.axes @ swing,
                         vehicle.acc + vehicle.axes @ push)


class Launched(_Sampled):
    """A sounding rocket: on its rail until ignition, a few seconds of thrust, then coasting upwards.

    The rail points `tilt` degrees from the vertical towards `heading`; thrust
    builds up and dies down smoothly within `ramp` seconds.
    """

    def __init__(self, lat_deg: float, lon_deg: float, h: float, ignition: float, burn: float, thrust_g: float,
                 tilt: float, heading: float, ramp: float = 0.25, duration: float = 80.0):
        step = 0.002
        t = np.arange(0, duration + BEFORE, step) - BEFORE
        g = 9.80665
        push = thrust_g * g * (_smoothstep((t - ignition) / ramp) - _smoothstep((t - ignition - burn) / ramp))
        i, psi = np.radians(tilt), np.radians(heading)
        rail = np.array([[np.sin(i) * np.sin(psi)], [np.sin(i) * np.cos(psi)], [np.cos(i)]])
        guided = rail * np.maximum(push - g * np.cos(i), 0)
        free = rail * push - np.array([[0.0], [0.0], [g]])
        left = _smoothstep((t - ignition - ramp) / 0.3)  # leaving the rail
        acc = guided * (1 - left) + free * left
        vel = np.concatenate([np.zeros((3, 1)), np.cumsum((acc[:, 1:] + acc[:, :-1]) * step / 2, 1)], 1)
        pos = np.concatenate([np.zeros((3, 1)), np.cumsum((vel[:, 1:] + vel[:, :-1]) * step / 2
                                                          - (acc[:, 1:] - acc[:, :-1]) * step**2 / 12, 1)], 1)
        lat, lon = np.radians(lat_deg), np.radians(lon_deg)
        axes = enu_axes(lat, lon).T
        super().__init__(step, to_ecef(lat, lon, h)[:, None] + axes @ pos, axes @ vel, axes @ acc)


class Orbiting(_Sampled):
    """A satellite in low Earth orbit, integrated in an inertial frame with the J2 term of gravity.

    `ahead`, `above` and `aside` (m) displace it from the given place in the
    orbit along its velocity, outwards and across: a second satellite in formation.
    """

    def __init__(self, altitude: float, inclination: float, node: float, latitude_arg: float,
                 ahead: float = 0.0, above: float = 0.0, aside: float = 0.0, duration: float = 80.0):
        step = 0.1
        a = A + altitude
        i, om, u = np.radians([inclination, node, latitude_arg])
        rot = np.array([[np.cos(om), -np.sin(om) * np.cos(i)], [np.sin(om), np.cos(om) * np.cos(i)], [0, np.sin(i)]])
        s = np.concatenate([a * rot @ [np.cos(u), np.sin(u)], np.sqrt(MU / a) * rot @ [-np.sin(u), np.cos(u)]])
        out, along = s[:3] / a, s[3:] / np.linalg.norm(s[3:])
        s[:3] += ahead * along + above * out + aside * np.cross(out, along)

        def gravity(r):
            d = np.linalg.norm(r)
            k = 1.5 * J2 * (A / d)**2
            z2 = 5 * (r[2] / d)**2
            return -MU * r / d**3 * np.array([1 + k * (1 - z2), 1 + k * (1 - z2), 1 + k * (3 - z2)])

        def rate(s):
            return np.concatenate([s[3:], gravity(s[:3])])

        states = [s]
        for _ in range(int((duration + BEFORE) / step) + 2):
            k1 = rate(s)
            k2 = rate(s + step / 2 * k1)
            k3 = rate(s + step / 2 * k2)
            k4 = rate(s + step * k3)
            s = s + step / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            states.append(s)
        states = np.array(states).T
        t = np.arange(states.shape[1]) * step
        co, si = np.cos(OMEGA_E * t), np.sin(OMEGA_E * t)
        r, v = states[:3], states[3:]
        g = np.array([gravity(x) for x in r.T]).T

        def to_fixed(x):
            return np.array([co * x[0] + si * x[1], -si * x[0] + co * x[1], x[2]])

        def cross_w(x):
            return OMEGA_E * np.array([-x[1], x[0], np.zeros_like(x[0])])

        rf = to_fixed(r)
        vf = to_fixed(v) - cross_w(rf)
        af = to_fixed(g) - 2 * cross_w(vf) - cross_w(cross_w(rf))
        super().__init__(step, rf, vf, af)
