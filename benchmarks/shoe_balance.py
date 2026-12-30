"""Nodal accounting of a change in friction heating on the actual dense paths."""
import argparse
import json

import numpy as np
from numpy.polynomial import legendre

from .shoe_face import heat_capacity
from .shoe_folds import dense_coupon
from .shoe_partition import compare as partition


def quadrature(order):
    """Differentiate the degree-seven dense trajectory on a unit interval."""
    if type(order) is not int or order < 1:
        raise ValueError("positive quadrature order required")
    grid = -np.cos(np.arange(8)*np.pi/7)
    nodes, weights = legendre.leggauss(order)
    coefficients = np.linalg.inv(legendre.legvander(grid, 7))
    slope = legendre.legvander(nodes, 6)@legendre.legder(coefficients)
    return (grid+1)/2, (nodes+1)/2, weights/2, 2*slope


def budget(paths, coupon, order):
    """Use integration by parts to avoid evaluating mechanical tangents."""
    mechanics, P, volume, H = coupon
    grid, nodes, weights, slope = quadrature(order)
    energies = {k: np.zeros(len(H)) for k in ("source", "bath", "conduction", "reversible")}
    for path, source, bath in paths:
        for a, b in zip(path.ts, path.ts[1:]):
            dt = b-a
            energies["source"] += source*dt
            u = path(a+grid*dt)[:-1].T
            ds = (slope@(u-u[0]))@P.T
            start, end = [mechanics(x)[0] for x in (u[0], u[-1])]
            # Integral T d(stress) = T1*(s1-s0) - integral (s-s0) dT.
            work = (300+P@u[-1])*(end-start)
            for x, w, dT in zip(path(a+nodes*dt)[:-1].T, weights, ds):
                stress, B, _ = mechanics(x)
                energies["bath"] += dt*w*(B@(bath-300-x))
                energies["conduction"] -= dt*w*(H@x)
                work -= w*(stress-start)*dT
            energies["reversible"] -= P.T@(volume*2e-5*work)
    return {key: value.tolist() for key, value in energies.items()}


def contrast(base, run, C, order):
    key = str(order)
    change = {name: np.array(vector)-base["audit"][key][name]
              for name, vector in run["audit"][key].items()}
    delta = np.array(run["end_K"])-base["end_K"]
    parts = {name: np.linalg.solve(C, q) for name, q in change.items()}
    residual = delta-sum(parts.values())
    low = int(np.argmin(delta))
    return dict(order=order, minimum_node=low, delta_min_K=float(delta[low]),
                at_minimum_K={k: float(v[low]) for k, v in parts.items()},
                totals_J={k: float(v.sum()) for k, v in change.items()},
                max_abs_balance_K=float(abs(residual).max()))


def compare(divisions=2, fraction=.5, samples=(4,), orders=(2, 4), method="DOP853"):
    coupon = dense_coupon(nodal=True, divisions=divisions)
    _, P, volume, _ = coupon
    C = ((1-fraction)*heat_capacity(P, volume, "lumped")
         + fraction*heat_capacity(P, volume, "consistent"))

    def audit(paths):
        return {str(order): budget(paths, coupon, order) for order in orders}

    result = partition(divisions=divisions, fraction=fraction, samples=samples,
                       shares=[1.], method=method, audit=audit)
    for trial in result["trials"]:
        if "corrections" in trial:
            base, full = trial["corrections"]
            if "audit" in base and "audit" in full:
                trial["balance"] = [contrast(base, full, C, order) for order in orders]
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", type=int, default=2)
    parser.add_argument("--fraction", type=float, default=.5)
    parser.add_argument("--samples", type=int, nargs="+", default=[4])
    parser.add_argument("--orders", type=int, nargs="+", default=[2, 4])
    parser.add_argument("--method", choices=["DOP853", "Radau"], default="DOP853")
    args = vars(parser.parse_args())
    print(json.dumps(dict(settings=args, **compare(**args)), allow_nan=False))
