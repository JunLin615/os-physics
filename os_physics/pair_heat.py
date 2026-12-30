"""Local temperature histories from friction work on a moving triangle chart."""
import numpy as np
from scipy.linalg import eigh

from . import pair_work
from .thermal_pulses import _array, _symmetric


def _extreme(values, lower, upper):
    """Maximum over three barycentric weights in a box on the unit simplex."""
    order = np.argsort(-values, axis=0)
    room = (upper-lower)[order]
    remaining = 1-lower.sum()
    if remaining < -1e-12 or upper.sum() < 1-1e-12:
        raise ArithmeticError("inconsistent material shape bounds")
    added = np.clip(remaining-np.cumsum(room, axis=0)+room, 0., room)
    return lower @ values+(added*np.take_along_axis(values, order, axis=0)).sum(axis=0)


def _timed(piece, values, factor, exponent):
    """Secant enclosure of the joint moving shape and thermal decay."""
    a, b = piece["fraction"]
    bary = piece["bary"]
    p = bary @ [1., a, a*a]
    q = p+.5*(b-a)*(bary[:, 1]+2*a*bary[:, 2])
    r = bary @ [1., b, b*b]
    A, B, C = p.sum(), q.sum(), r.sum()
    if min(A, B, C) <= 0:
        return None
    v0, v1 = (p/A) @ values, (r/C) @ values
    # Elevate the numerator and subtract the denominator times the
    # straight path. The two endpoint Bernstein residuals vanish.
    e1 = (p+2*q) @ values-A*v1-2*B*v0
    e2 = (r+2*q) @ values-C*v0-2*B*v1
    shape = np.maximum(abs(e1), abs(e2))/(3*min(A, B, C))
    curvature = abs(exponent)*(2*abs(v1-v0)+abs(exponent)*np.maximum(abs(v0), abs(v1)))
    margin = factor.max(axis=0)*(shape+curvature/8)
    t = np.array(piece["mean_fraction"])[:, None]
    means = (1-t)*factor[0]*v0+t*factor[1]*v1
    return means.min(axis=0)-margin, means.max(axis=0)+margin


def _leg(report, duration, area, share, modes, rates):
    lower = np.zeros_like(rates)
    upper = np.zeros_like(rates)
    deposited = np.zeros((len(rates), 2))
    for row in report["bins"]:
        for piece in row["pieces"]:
            if "work_range_J_m2" in piece:
                mass = area*np.array(piece["work_range_J_m2"])
            else:
                mass = area*piece["work_J_m2"]
            ids = np.array(piece["nodes"])+1
            centre, radius = map(np.asarray, (piece["centre"], piece["radius"]))
            lo, hi = np.maximum(centre-radius, 0.), np.minimum(centre+radius, 1.)
            # All work on a piece follows the same pair. Keep the two
            # bodies together before taking either extremum.
            values = share*modes[0]+(1-share)*modes[ids]
            if np.isscalar(mass):
                values *= mass
            low, high = -_extreme(-values, lo, hi), _extreme(values, lo, hi)
            if not np.isscalar(mass):
                low *= np.where(low < 0, mass[1], mass[0])
                high *= np.where(high > 0, mass[1], mass[0])
            start, end = piece["fraction"]
            factor = np.exp((np.array([start, end])[:, None]-1)*duration*rates)
            bottom, top = (factor*low).min(axis=0), (factor*high).max(axis=0)
            if "mean_fraction" in piece:
                pair = _timed(piece, values, factor, (end-start)*duration*rates)
                if pair is not None:
                    l, h = pair
                    new_low = np.maximum(bottom, l*np.where(l < 0, mass[1], mass[0]))
                    new_high = np.minimum(top, h*np.where(h > 0, mass[1], mass[0]))
                    # Keep the original enclosure on disagreement at roundoff.
                    ok = new_low <= new_high
                    bottom, top = np.where(ok, new_low, bottom), np.where(ok, new_high, top)
            lower += bottom
            upper += top
            deposited[0] += mass*share
            deposited[ids] += mass*(1-share)*np.column_stack((lo, hi))
    return np.column_stack((lower, upper)), deposited


def _linear(matrix, bounds):
    return np.maximum(matrix, 0.) @ bounds+np.minimum(matrix, 0.) @ bounds[:, ::-1]


def solve(*, path, duration_s, area_m2, shoe_share, capacity_J_K, conductance_W_K,
          initial_rise_K, probes=None, stroke_divisions=None, stroke_panels=1, stroke_timing=False):
    """One shoe point (node zero), followed by platen nodes in reference order."""
    if (not isinstance(path, dict) or not {"platen_xyz_m", "point_xyz_m",
                                           "platen_reference_yz_m"} <= path.keys()
            or type(area_m2) not in (float, int) or not 0 < area_m2 < np.inf
            or type(shoe_share) not in (float, int) or not 0 <= shoe_share <= 1):
        raise ValueError("pair_work path, positive reference area and share in [0,1] required")
    count = len(path["point_xyz_m"])-1
    n = len(path["platen_reference_yz_m"])+1
    times = _array(duration_s, (count,), "durations")
    if count < 1 or len(path["platen_xyz_m"]) != count+1 or np.any(times <= 0):
        raise ValueError("one positive duration per paired step required")
    C = _symmetric(capacity_J_K, n, "capacity")
    K = _symmetric(conductance_W_K, n, "conductance")
    initial = _array(initial_rise_K, (n,), "initial rise")
    try:
        rates, U = eigh(K, C)
    except np.linalg.LinAlgError as exc:
        raise ValueError("check positive definite capacity") from exc
    if rates[0] < -64*n*np.finfo(float).eps*np.max(abs(rates)):
        raise ValueError("expected passive conductance")
    if probes is not None and (not isinstance(probes, dict) or not probes or
                               any(not isinstance(k, str) or not k.strip() for k in probes)):
        raise ValueError("supply named probe rows")
    rows = {k: _array(v, (n,), "probe") @ U for k,v in (probes or {}).items()}
    state = np.repeat((U.T @ C @ initial)[:, None], 2, axis=1)
    if type(stroke_timing) is not bool or stroke_timing and stroke_divisions is None:
        raise ValueError("boolean stroke_timing requires stroke_divisions when enabled")
    if stroke_divisions is not None:
        alternate = state.copy()
    elif stroke_panels != 1 or type(stroke_panels) is not int:
        raise ValueError("stroke_panels requires stroke_divisions")
    history = []
    for j, dt in enumerate(times):
        data = {k:v for k,v in path.items() if k not in ("kind", "metadata")}
        for key in ("point_xyz_m", "platen_xyz_m"):
            data[key] = data[key][:j+2]
        report = pair_work.solve(**data)
        added, deposited = _leg(report, dt, area_m2, shoe_share, U, rates)
        state = state*np.exp(-rates*dt)[:, None]+added
        history.append(dict(work_J=area_m2*report["work_J_m2"],
                            trace_loss_J=area_m2*report["trace_loss_J_m2"],
                            above_J=(area_m2*np.array(report["above_J_m2"])).tolist(),
                            over_capacity=report["over_capacity"], missing=report["missing"],
                            full_span_over=report["full_span_over"],
                            deposited_J=deposited.tolist(), end_range_K=_linear(U, state).tolist(),
                            probes_K={k:_linear(v, state).tolist() for k,v in rows.items()}))
        if stroke_divisions is not None:
            if j == 0:
                from ._stroke_heat import independent
                replay = independent(path, stroke_divisions, stroke_panels, area_m2, stroke_timing)
            leg = replay[j]
            heat, inputs = _leg({"bins": [leg]}, dt, area_m2, shoe_share, U, rates)
            alternate = alternate*np.exp(-rates*dt)[:, None]+heat
            history[-1]["stroke_replay"] = dict(
                strokes=leg["strokes"], work_range_J=leg["work_range_J"],
                deposited_J=inputs.tolist(), end_range_K=_linear(U, alternate).tolist(),
                probes_K={k:_linear(v, alternate).tolist() for k,v in rows.items()})
        if "storage_changes" in report:
            history[-1]["storage_changes"] = [p for p in report["storage_changes"] if p["leg"] == j]
    return dict(history=history)
