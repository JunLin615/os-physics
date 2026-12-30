"""Bound contact over prescribed histories of a quadratic stop face."""
from math import fsum

import numpy as np

from ._stop_integrals import areas, integrate, vertex_loads
from .stop_bounds import _basis, _children, _validate


def _hermite(t, h):
    """Map two endpoint positions and velocities to value and physical rate."""
    s = 1.-t
    return (np.array([s*s*(1.+2*t), h*t*s*s, t*t*(1.+2*s), -h*t*t*s]),
            np.array([-6*t*s/h, s*(1.-3*t), 6*t*s/h, t*(3*t-2.)]))


def _panel(a, b, h):
    """Bernstein maps on [a,b] as fractions of a single input interval."""
    p, u = _hermite(a, h)
    q, v = _hermite(b, h)
    w = _hermite(.5*(a+b), h)[1]
    third = (b-a)*h/3.
    return np.stack((p, p+third*u, q-third*v, q)), np.stack((u, 2*w-.5*(u+v), v))


def _remainder(a, b, h):
    """Hermite remainder factors for bounded fourth derivative on one time panel."""
    # Reflect the panel toward the nearest endpoint. For x in [0,1/2]
    # the derivative error kernel is negative only before the root r.
    left = min(a, 1.-b)
    right = .5 if a <= .5 <= b else min(b, 1.-a)
    position = (right*(1.-right))**2/24.
    peak = min(right, max(left, (3.-np.sqrt(3.))/6.))
    signed = peak*(1.-peak)*(1.-2.*peak)/12.
    r = max(0., (3.*right-1.)/(2.*right)) if right else 0.
    correction = right*(1.-right)*r**4/6.
    return h**4*position, h**3*(signed+correction)


def _band(matrix, data, errors, shapes, gap, offset):
    values = (matrix @ data) @ shapes.T+offset
    spread = (abs(matrix) @ errors) @ abs(shapes.T)+gap
    return np.stack(((values-spread).min(axis=0), (values+spread).max(axis=0))).reshape(2, -1, 3, 3)


def _table(data, shape, name, nonnegative=False):
    table = np.asarray(data)
    if (table.shape != shape or table.dtype.kind not in "fiu" or not np.isfinite(table).all()
            or (nonnegative and (table < 0.).any())):
        raise ValueError(f"invalid {name}, expected finite {shape} values"
                         + (" with no negative entries" if nonnegative else ""))
    return table.astype(float)


def solve(area_m2, stiffness_N_m3, times_s, penetration_m, velocity_m_s,
          *, depth=3, panels=16, node_error_m=None, velocity_error_m_s=None, gap_error_m=0.,
          fourth_derivative_m_s4=None, acceleration_m_s2=None, shared_velocity=False,
          impulse_center=False, joint_knots=False, subdivisions=1, parabolic_bounds=False):
    """Use six P2 nodes per time in order 0,1,2,01,12,20. Positive rates close the gap."""
    if type(impulse_center) is not bool:
        raise ValueError("impulse_center must be boolean")
    if type(panels) is not int or panels < 1:
        raise ValueError("positive integer panels required")
    if type(gap_error_m) not in (int, float) or not 0 <= gap_error_m < np.inf:
        raise ValueError("nonnegative finite gap_error_m required")
    t = np.asarray(times_s)
    if t.ndim != 1 or len(t) < 2:
        raise ValueError("two or more times required")
    t = _table(t, t.shape, "times_s")
    if np.any(np.diff(t) <= 0.) or not np.isfinite(t[-1]-t[0]):
        raise ValueError("strictly increasing times with finite duration required")
    shape = (len(t), 6)
    p = _table(penetration_m, shape, "penetration_m")
    v = _table(velocity_m_s, shape, "velocity_m_s")
    dp = np.zeros(shape) if node_error_m is None else _table(node_error_m, shape, "node_error_m", True)
    dv = np.zeros(shape) if velocity_error_m_s is None else _table(velocity_error_m_s, shape, "velocity_error_m_s", True)
    limit = None if fourth_derivative_m_s4 is None else _table(
        fourth_derivative_m_s4, (len(t)-1, 6), "fourth_derivative_m_s4", True)
    acceleration = None if acceleration_m_s2 is None else _table(
        acceleration_m_s2, (len(t)-1, 6), "acceleration_m_s2", True)
    if limit is not None and acceleration is not None:
        raise ValueError("choose a fourth derivative or acceleration envelope")
    if type(shared_velocity) is not bool or (shared_velocity and acceleration is None):
        raise ValueError("shared_velocity requires a boolean and acceleration limits when enabled")
    if type(parabolic_bounds) is not bool or (parabolic_bounds and acceleration is None):
        raise ValueError("parabolic_bounds requires a boolean and acceleration limits when enabled")
    windows = None
    if shared_velocity:
        from ._stop_acceleration import knot_velocity

        windows = knot_velocity(t, p, v, dp, dv, acceleration)
    if type(joint_knots) is not bool or (joint_knots and acceleration is None):
        raise ValueError("joint_knots requires a boolean and acceleration limits when enabled")
    if type(subdivisions) is not int or subdivisions < 1 or panels % subdivisions:
        raise ValueError("subdivisions must be a positive integer divisor of panels")
    if subdivisions > 1 and not joint_knots:
        raise ValueError("subdivisions above one require joint_knots")
    positions = None
    if joint_knots:
        from .stop_reach import solve as reach

        check = reach(t, p, v, acceleration, node_error_m=dp, velocity_error_m_s=dv, project=True)
        if check["status"] == "infeasible":
            raise ValueError("incompatible joint knots, use stop_reach with project for evidence")
        positions = np.stack([node["penetration_range_m"] for node in check["nodes"]], axis=1)
        projected = np.stack([node["velocity_range_m_s"] for node in check["nodes"]], axis=1)
        if windows is not None:
            projected[..., 0] = np.maximum(projected[..., 0], windows[..., 0])
            projected[..., 1] = np.minimum(projected[..., 1], windows[..., 1])
        windows = projected
    if subdivisions > 1:
        refined = reach(t, p, v, acceleration, node_error_m=dp, velocity_error_m_s=dv, project=True,
                        subdivisions=subdivisions)
        if refined["status"] == "infeasible":
            raise ValueError("incompatible interior knots, use stop_reach with subdivisions for evidence")
        interior = np.stack([node["penetration_range_m"] for node in refined["nodes"]], axis=1)
        speeds = np.stack([node["velocity_range_m_s"] for node in refined["nodes"]], axis=1)
    scale = _validate(area_m2, p[0], stiffness_N_m3, depth)
    children = _children()
    mapped = children[:, None] @ _basis().transpose(0, 3, 1, 2) @ children[:, None].transpose(0, 1, 3, 2)
    shapes = mapped.transpose(0, 2, 3, 1).reshape(-1, 6)

    def snapshot(i):
        band = _band(np.eye(1), p[i:i+1], dp[i:i+1], shapes, gap_error_m, 0.)
        return integrate(band, np.zeros_like(band), depth, scale)[:2]

    def report(total, duration):
        active, advancing, impulse, stored, rate, work = total[:6]
        extra = {}
        if impulse_center:
            weights = total[6:]
            center = None
            if impulse[0] > 0.:
                center = []
                for i, (lo, hi) in enumerate(weights):
                    # The fraction increases with this vertex and decreases
                    # with the other two. Never divide by an uncertain zero.
                    rest = weights[[(i+1)%3, (i+2)%3]].sum(axis=0)
                    center.append([float(lo/(lo+rest[1])) if lo else 0.,
                                   float(hi/(hi+rest[0])) if hi else 0.])
            extra = dict(vertex_impulse_N_s=weights.tolist(), impulse_center_barycentric=center)
        return dict(duration_s=float(duration), mean_active_m2=(active/duration).tolist(),
                    mean_advancing_m2=(advancing/duration).tolist(), impulse_N_s=impulse.tolist(),
                    mean_energy_J=(stored/duration).tolist(), integrated_rate_N=rate.tolist(),
                    integrated_power_J=work.tolist(), **extra)

    def accumulate(values):
        data = np.stack(values)
        return np.array([[fsum(data[:, i, j]) for j in range(2)] for i in range(data.shape[1])])

    rows, totals = [], []
    for i, h in enumerate(np.diff(t)):
        # Center the nominal position before differentiating. The common gap
        # cancels in velocity. Independent input errors use the original map.
        data = np.stack((np.zeros(6), v[i], p[i+1]-p[i], v[i+1]))
        errors = np.stack((dp[i], dv[i], dp[i+1], dv[i+1]))
        remainder = None if limit is None else limit[i] @ abs(shapes.T)
        if acceleration is not None:
            from ._stop_acceleration import envelopes, from_windows

            knots = slice(i, i+2)
            cone = envelopes(h, p[knots], v[knots], dp[knots], dv[knots], acceleration[i], shapes, gap_error_m,
                             None if windows is None else windows[knots],
                             None if positions is None else positions[knots], parabolic_bounds)
        if subdivisions > 1:
            bridges = []
            for k in range(i*subdivisions, (i+1)*subdivisions):
                bridges.append(from_windows(h/subdivisions, acceleration[i], shapes, gap_error_m,
                                            speeds[k:k+2], interior[k:k+2], parabolic_bounds))
        contributions = []
        for j in range(panels):
            a, b = j/panels, (j+1)/panels
            if acceleration is not None:
                x, y, mean = cone(a, b)
                if subdivisions > 1:
                    size = panels//subdivisions
                    part, index = divmod(j, size)
                    px, py, lower = bridges[part](index/size, (index+1)/size)
                    for band, other in ((x, px), (y, py)):
                        band[0] = np.maximum(band[0], other[0])
                        band[1] = np.minimum(band[1], other[1])
                        if np.any(band[0] > band[1]):
                            raise ArithmeticError("empty motion intersection, check input and precision")
                    mean = max(mean, lower)
            else:
                position, speed = _panel(a, b, h)
                x = _band(position, data, errors, shapes, gap_error_m, p[i] @ shapes.T)
                y = _band(speed, data, errors, shapes, 0., 0.)
            if remainder is not None:
                pos, vel = _remainder(a, b, h)
                signed = np.array([-1., 1.])[:, None, None, None]*remainder.reshape(1, -1, 3, 3)
                x += signed*pos
                y += signed*vel
            active, advancing = areas(x, y, depth, area_m2)
            integrals = integrate(x, y, depth, scale)
            if acceleration is not None and mean > 0.:
                # Jensen for compression and energy, then integral <= peak * area.
                integrals[0, 0] = max(integrals[0, 0], scale*mean)
                integrals[1, 0] = max(integrals[1, 0], .5*scale*mean**2)
                active[0] = max(active[0], area_m2*mean/x[1].max())
            if impulse_center:
                integrals = np.vstack((integrals, vertex_loads(x, depth, scale)))
            contributions.append(np.vstack((active, advancing, integrals)))
        row = accumulate(contributions)*(h/panels)
        totals.append(row)
        rows.append(dict(start_s=float(t[i]), end_s=float(t[i+1]), **report(row, h)))
    change = snapshot(len(t)-1)-snapshot(0)[:, ::-1]
    assumption = {} if limit is None else {"fourth_derivative_m_s4": limit.tolist()}
    if acceleration is not None:
        assumption["acceleration_m_s2"] = acceleration.tolist()
    if windows is not None:
        assumption["shared_velocity_m_s"] = windows.tolist()
    if positions is not None:
        assumption.update(shared_penetration_m=positions.tolist(), joint_status=check["status"])
    if subdivisions > 1:
        assumption.update(subdivisions=subdivisions, expanded_times_s=refined["expanded_times_s"],
                          expanded_penetration_m=interior.tolist(), expanded_velocity_m_s=speeds.tolist(),
                          expanded_status=refined["status"])
        if refined["status"] == "feasible":
            assumption["joint_status"] = "feasible"
    return dict(intervals=rows, depth=depth, panels=panels, force_change_N=change[0].tolist(), **assumption,
                stored_change_J=change[1].tolist(), **report(accumulate(totals), t[-1]-t[0]))
