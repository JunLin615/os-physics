"""Compare inverse Laplace and Newmark exposures for a fixed linear fixture ramp."""
import argparse
from functools import lru_cache
import json

import numpy as np
from scipy.sparse.linalg import splu

from .fixture_dynamic import exposure
from .fixture_initial_ramp import prepare, temperatures
from .fixture_pressure_replay import replay
from .fixture_ramp_direction import direction
from .fixture_transfer import GAP, SIZE, basis, mesh, tetra_model
from .fixture_trilinear import assemble
from .panel_transform import invert


def primitive(mass, stiffness, damping, load, probe, duration):
    """Laplace transform of the integrated probe for forcing load*t/duration."""
    @lru_cache(maxsize=512)
    def transform(s):
        operator = (stiffness+s*damping+s**2*mass).tocsc()
        solve = splu(operator, permc_spec="MMD_AT_PLUS_A").solve
        return (probe @ solve(load))/(duration*s**3)
    return transform


def ramp(mass, stiffness, damping, load, probe, duration, steps, gate):
    """Newmark average acceleration from rest with a fixed factorization."""
    h = duration/steps
    b, c = h/2, (h/2)**2
    solve = splu((mass+b*damping+c*stiffness).tocsc()).solve
    u, v, a = np.zeros((3, len(probe)))
    rows = [dict(time_s=0., tilt_nrad=0., tilt_rate_nrad_s=0.)]
    for i in range(1, steps+1):
        trial, speed = u+h*v+c*a, v+b*a
        a = solve(load*(i/steps)-stiffness @ trial-damping @ speed)
        u, v = trial+c*a, speed+b*a
        rows.append(dict(time_s=i*h, tilt_nrad=probe @ u, tilt_rate_nrad_s=probe @ v))
    return exposure(rows, *gate)["mean_nrad"]


def alias_scale(stiffness, load, probe, duration, gate):
    """Energy scale for symmetric positive stiffness and passive damping."""
    solve = splu(stiffness.tocsc()).solve
    norms = np.array([x @ solve(x) for x in (load, probe)])
    if not np.isfinite(norms).all() or np.any(norms < 0):
        raise ArithmeticError("invalid static energy norm")
    a, b = gate
    return np.prod(np.sqrt(norms))*(a*a+b*b)/(duration*(b-a))


def odd_tail(shift, start):
    """Sum of (2j+1)^2 exp(-2j shift) from j=start."""
    q = np.exp(-2*shift)
    if q == 0.:
        raise ArithmeticError("alias ratio underflow")
    d = -np.expm1(-2*shift)
    m = 2*start+1
    with np.errstate(all="raise"):
        try:
            return q**start*(m*m/d+4*m*q/d**2+4*q*(1+q)/d**3)
        except FloatingPointError as exc:
            raise ArithmeticError("alias estimate outside floating-point range") from exc


def extrapolate(scale, low, high, coarse, fine):
    """Cancel the first image. No Euler truncation or roundoff allowance."""
    if not 0 < low < high < np.inf:
        raise ValueError("positive increasing contour shifts required")
    ratio = np.exp(-2*(high-low))
    denom = -np.expm1(-2*(high-low))
    return dict(mean_nrad_K=fine+ratio*(fine-coarse)/denom,
                low_alias_nrad_K=scale*odd_tail(low, 1),
                high_alias_nrad_K=scale*odd_tail(high, 1),
                remaining_alias_nrad_K=scale*(odd_tail(high, 2)+ratio*odd_tail(low, 2))/denom)


def check(steps=(8, 16, 32, 64, 128), orders=(12, 20), shift=12., lower_shift=None):
    if (not steps or not orders or any(type(n) is not int or n < 1 for n in (*steps, *orders))
            or not 0 < shift < np.inf):
        raise ValueError("positive time counts, inversion orders and shift required")
    if lower_shift is not None and not 0 < lower_shift < shift:
        raise ValueError("lower shift must be positive and below shift")
    problem = initial_problem()
    if "unresolved" in problem:
        return problem
    args, gate = problem["args"], problem["gate"]
    _, k, _, load, probe, duration = args
    transform = primitive(*args)
    contour = []
    if lower_shift is not None:
        scale = alias_scale(k, load, probe, duration, gate)
    for order in orders:
        a, b = (invert(transform, t, order, shift) for t in gate)
        contour.append(dict(order=order, mean_nrad_K=(b-a)/(gate[1]-gate[0])))
        if lower_shift is not None:
            x, y = (invert(transform, t, order, lower_shift) for t in gate)
            low = (y-x)/(gate[1]-gate[0])
            pair = extrapolate(scale, lower_shift, shift, low, contour[-1]["mean_nrad_K"])
            contour[-1].update(lower_shift=lower_shift, lower_nrad_K=low, paired=pair)
    history = [dict(steps=n, mean_nrad_K=ramp(*args, n, gate)) for n in steps]
    return dict(gate_s=gate, shift=shift, contour=contour, newmark=history)


def initial_problem(run=None):
    if run is None:
        run = prepare()
    if "unresolved" in run:
        return run
    duration, gate = 6.e-6, (5.e-7, 1.5e-6)
    start = temperatures(run, .01, 1)[0]
    records = []
    try:
        replay(dict(run, tolerance_N=1.e-11), [start], duration, 2700., 635.18, 1.02558e-6,
               observe=lambda state, frame, u: records.append(state))
    except ArithmeticError as exc:
        return dict(unresolved=str(exc), stage="initial")
    state, = records
    solid = run["mechanical"]
    coords = np.asarray(mesh(solid, SIZE, "bench")["nodes_m"])
    transfer = basis(coords, run["thermal"], "P1")
    settings = dict(plane=solid[0]//10, layers=solid[2], gap_nm=GAP)
    body = tetra_model(settings, run["depth"], run["reverse_z"])["structure"]
    dk, df, *_ = assemble(body, transfer @ (start-(300.-299.98)), solid,
                          direction=transfer @ direction(run["thermal"], 1.))
    free = state["free"]
    mass = 2700.*state["volume"][free][:, free]
    k = state["stiffness"][free][:, free]
    d = 635.18*mass+1.02558e-6*state["bulk"][free][:, free]
    probe = np.zeros_like(state["initial"])
    probe[state["probe_dofs"]] = [1.e9/.008, -1.e9/.008]
    load = (df-dk @ state["initial"])[free]
    args = mass, k, d, load, probe[free], duration
    return dict(args=args, gate=gate, bulk=state["bulk"][free][:, free])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--steps", type=int, nargs="+", default=[8, 16, 32, 64, 128])
    p.add_argument("--orders", type=int, nargs="+", default=[12, 20])
    p.add_argument("--shift", type=float, default=12.)
    p.add_argument("--lower-shift", type=float)
    print(json.dumps(check(**vars(p.parse_args())), allow_nan=False))
