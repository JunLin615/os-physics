"""Test a continuous shoe displacement bound on both evolving contact paths."""
import argparse
import json
from math import comb

import numpy as np
from scipy.sparse.linalg import splu

from .fixture_initial_ramp import prepare
from .fixture_mass_aperture import aperture, pitch
from .fixture_mass_coupled import joint
from .fixture_mass_front import band, pieces
from .fixture_mass_rk import model
from .fixture_pressure import _children, _controls


def controls(shape, *, local=False):
    """Rows mapping nodal values to twice subdivided Bernstein coefficients."""
    children = _children()
    rows = []
    for field in np.eye(np.prod(shape)):
        blocks = _controls(field.reshape(shape))
        for _ in range(2):
            blocks = (children @ blocks[:, None] @ children.transpose(0, 2, 1)).reshape(-1, 3, 3)
        rows.append(blocks.ravel())
    matrix = np.stack(rows, axis=1)
    if local:
        return matrix.reshape(-1, 9, matrix.shape[-1])
    return np.unique(matrix, axis=0)


def peak(nodes, values):
    """Upper bound absolute degree-seven motion over all spatial controls."""
    t = .5*(1+nodes)
    b = np.stack([comb(7, i)*t**i*(1-t)**(7-i) for i in range(8)], axis=1)
    return np.max(abs(values @ np.linalg.pinv(b).T), axis=(-1, -2))


def advance(position, energy, step, gain, slope, drive=0.):
    """Compare P'=E, E'=drive + slope*gain*(max_trace + gain*P)."""
    start, h, motion, drift, defect = step
    p = position+drift
    e = energy+defect
    rate = np.sqrt(np.sum(gain*gain*slope))
    r = rate*h
    if not 0 <= r < 700.:
        raise ArithmeticError("contact comparison growth unresolved")
    a = drive+np.sum(slope*gain*(motion+gain*p))
    s = np.sinh(r)/r if r else 1.
    c = 2*(np.sinh(.5*r)/r)**2 if r else .5
    position = p+h*s*e+h*h*c*a
    energy = e*np.cosh(r)+h*s*a
    if not np.isfinite([position, energy]).all():
        raise ArithmeticError("nonfinite contact comparison")
    return position, energy


def propagate(paths, gain, bands, alpha, gate):
    p = e = q = z = mean = width = 0.
    for base, delta in zip(*paths, strict=True):
        t, h = base[:2]
        if (t, h) != delta[:2]:
            raise ValueError("expected paired time pieces")
        for limit, slope in bands:
            if limit <= np.max(base[2]+delta[2]+gain*(p+q)):
                continue
            u, v = advance(p, e, base, gain, slope)
            # The difference sees the baseline velocity error through alpha*M.
            w, y = advance(q, z, delta, gain, slope, drive=alpha*v)
            needed = np.max(base[2]+delta[2]+gain*(u+w))
            if needed < limit:
                break
        else:
            return dict(unresolved="insufficient displacement width", start_s=t,
                        trial_m=np.max(base[2]+delta[2]+gain*(p+q)))
        p, e, q, z = u, v, w, y
        width = max(width, needed)
        mean += q*max(0., min(t+h, gate[1])-max(t, gate[0]))/(gate[1]-gate[0])
    return dict(required_m=width, baseline_speed_error_sqrtkg_m_s=e,
                change_speed_error_sqrtkg_m_s=z, mean_error_sqrtkg_m=mean)


def check(width_nm=.15, depth=6, tolerance=1.e-8, beta=1.8e-8, levels=48, local=False):
    if type(levels) is not int or levels < 1:
        raise ValueError("positive number of displacement levels required")
    if not 1.e-13 <= tolerance < 1. or not 0 <= beta < np.inf:
        raise ValueError("tolerance in [1e-13, 1) and nonnegative beta required")
    if (not 0 < width_nm < np.inf or type(depth) is not int or depth < (2 if local else 0)):
        raise ValueError("positive finite width, depth >= 0 (>= 2 for local) required")
    run = prepare()
    if "unresolved" in run:
        return run
    op, probes = {}, {}

    def register(body, free, volume):
        probes.update(area=aperture(body)[free], pitch=pitch(body, volume)[free])

    try:
        _, probes["point"], _ = model(run, operators=op, geometry=register)
    except ArithmeticError as exc:
        return dict(unresolved=str(exc), stage="initial")
    m, k, bulk = (op[name] for name in ("mass", "stiffness", "bulk"))
    trace, grid = op["trace"], op["penetration_m"]
    solve = splu(m.tocsc()).solve
    basis = controls(grid.shape, local=local)
    gram = trace @ solve(trace.T.toarray())
    gain = np.sqrt(np.max(np.sum((basis @ gram)*basis, axis=-1), axis=-1))
    paths = ([], [])

    def record(path):
        def observe(t, h, nodes, u, drift, defect):
            path.append((t, h, peak(nodes, basis @ (trace @ u)), drift, defect))
        return observe

    gate, duration, alpha = (5.e-7, 1.5e-6), 6.e-6, 635.18
    material = (op["stiffness_change"], beta, op["quadratic_force"], op["cubic_force"])
    if local:
        blocks = (basis @ grid.ravel()).reshape(-1, 3, 3)
    bands = []
    for i in range(1, levels+1):
        width = width_nm*1.e-9*i/levels
        if local:
            areas = pieces(blocks+width, depth-2)-pieces(blocks-width, depth-2)[:, ::-1]
            areas = areas.clip(min=0.)
            total = areas.sum(axis=0).tolist()
            slope = areas[:, 1]
        else:
            total = band(grid, width, depth, 1)["switchable_m2"]
            slope = total[1]
        bands.append((width, 1.e12*slope))
    try:
        row = joint(m, k, beta*bulk, op["linear_force"][op["free"]], probes, duration, gate,
                    alpha, tolerance, material=material, observers=tuple(map(record, paths)))
        test = propagate(paths, gain, bands, alpha, gate)
    except ArithmeticError as exc:
        return dict(unresolved=str(exc), stage="propagation")
    out = dict(beta_s=beta, tolerance=tolerance, depth=depth, gate_s=gate,
               trace_gain_per_sqrtkg=np.max(gain), switchable_m2=total, local=local,
               assumed_m=width, comparison=test)
    out["levels"] = levels
    if "unresolved" in test:
        return dict(out, unresolved="insufficient displacement width")
    for key, g in probes.items():
        change = row["changes"][key]
        change["moving_radius_nrad"] = np.sqrt(g @ solve(g))*test["mean_error_sqrtkg_m"]
    return dict(out, changes=row["changes"])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--width-nm", type=float, default=.15)
    p.add_argument("--depth", type=int, default=6)
    p.add_argument("--tolerance", type=float, default=1.e-8)
    p.add_argument("--beta", type=float, default=1.8e-8)
    p.add_argument("--levels", type=int, default=48)
    p.add_argument("--local", action="store_true")
    print(json.dumps(check(**vars(p.parse_args())), allow_nan=False))
