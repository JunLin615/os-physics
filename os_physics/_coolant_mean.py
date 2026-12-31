"""Pressure-driven carrier inertia between stirred adiabatic reservoirs."""

import numpy as np
from scipy.optimize import root


def _curve(stream, impedance):
    if set(stream) - {"mean_drag_Pa_s_m3", "quadratic_Pa_s2_m6", "pump_curve"}:
        raise ValueError("use mean drag, quadratic resistance and optional pump curve")
    table = stream.get("pump_curve")
    if table is None and "pump_curve" not in stream:
        return None
    data = np.asarray(table, float)
    if (data.ndim != 2 or data.shape[1] != 3 or len(data) < 2
            or not np.isfinite(data).all() or np.any(np.diff(data[:, 0]) <= 0)
            or np.any(data[:, 2] < 0)):
        raise ValueError("pump curve needs increasing signed m3/s, rise Pa and nonnegative loss W")
    # Positive diagonal slope plus the positive semidefinite coupled
    # compression term guarantees at most one admissible midpoint.
    if np.any(np.diff(data[:, 1])/np.diff(data[:, 0]) >= impedance):
        raise ValueError("reduce jacket step for rising pump characteristic")
    return data.T


def advance(tanks, streams, dt, initial):
    pipes = tanks.pipes
    area = np.array([p["area_m2"] for p in pipes])
    inertia = tanks.rho*np.array([p["length_m"] for p in pipes])/area
    if tanks.phases and tanks.phases.pipe:
        inertia = tanks.phases.pipe.inertia
    start, end = np.asarray([p["ends"] for p in pipes]).T
    linear = np.array([s.get("mean_drag_Pa_s_m3", 0.) for s in streams], float)
    quad = np.array([s.get("quadratic_Pa_s2_m6", 0.) for s in streams], float)
    if (linear.shape != initial.shape or quad.shape != initial.shape
            or not np.all(np.isfinite([linear, quad])) or np.any(linear < 0) or np.any(quad < 0)):
        raise ValueError("give finite nonnegative mean resistances")
    impedance = 2*inertia/dt + linear
    curves = [_curve(s, z) for s, z in zip(streams, impedance)]
    cushion = tanks.capacity-tanks.volume
    exponent = tanks.gamma-1

    def exchange(q):
        delta = (np.bincount(end, q, len(cushion))-np.bincount(start, q, len(cushion)))*dt
        return delta/cushion

    def forces(q):
        # Bound trial iterates only. Recheck the accepted solution below.
        x = np.minimum(exchange(q), np.nextafter(1., 0.))
        factor = np.divide(np.expm1(-exponent*np.log1p(-x)), exponent*x,
                           out=np.ones_like(x), where=x != 0)
        mean = tanks.pressure*factor
        head = np.array([0. if c is None else np.interp(v, c[0], c[1])
                         for c, v in zip(curves, q)])
        drag = (linear+quad*abs(q))*q
        if tanks.ports:
            drag += tanks.ports.drops(q).sum(axis=0)
        return mean[start]-mean[end], head, drag

    def residual(q):
        pressure, head, drag = forces(q)
        return 2*inertia*(q-initial)/dt - pressure - head + drag

    scale = np.maximum(abs(initial), np.max(tanks.pressure)/impedance)
    result = root(lambda u: residual(u*scale), initial/scale, tol=1e-11)
    q = result.x*scale
    error = residual(q)
    if (not np.isfinite(error).all() or np.max(abs(error)) > 1e-9*np.max(tanks.pressure)
            or np.any(exchange(q) >= 1)):
        raise ValueError("unresolved mean momentum or exhausted cushion, reduce jacket step")
    loss = np.zeros_like(q)
    for i, curve in enumerate(curves):
        if curve is not None:
            if not curve[0, 0] <= q[i] <= curve[0, -1]:
                raise ValueError("mean midpoint outside pump curve")
            loss[i] = np.interp(q[i], curve[0], curve[2])
    pressure, head, drag = forces(q)
    final = 2*q-initial
    audit = dict(initial_m3_s=initial.tolist(), midpoint_m3_s=q.tolist(),
                 final_m3_s=final.tolist(), reversal=(initial*final < 0).tolist(),
                 pressure_drop_Pa=pressure.tolist(), pump_rise_Pa=head.tolist(),
                 pump_work_J=(dt*q*head).tolist(), drag_heat_J=(dt*q*drag).tolist(),
                 kinetic_change_J=(.5*inertia*(final**2-initial**2)).tolist(),
                 impulse_N_s=(dt*area*(pressure+head-drag)).tolist(),
                 momentum_change_N_s=(area*inertia*(final-initial)).tolist(),
                 impulse_error_N_s=(area*dt*error).tolist())
    if tanks.ports:
        audit["ports"] = tanks.ports.constant(q, dt)
        audit["drag_heat_J"] = (dt*(linear+quad*abs(q))*q**2).tolist()
    return final, audit, [dict(flow_m3_s=v, pump_loss_W=w) for v, w in zip(q, loss)]
