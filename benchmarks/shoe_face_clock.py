"""Continuous-time reference for a warm bath with nonzero background coupling."""
import argparse
import json

import numpy as np
from scipy.integrate import solve_ivp

from .shoe_face import heat_capacity
from .shoe_folds import dense_coupon, geometry


def background_matrix(divisions, coefficient):
    """Consistent surface mass times background conductance on the entire face."""
    if not 0 <= coefficient < np.inf:
        raise ValueError("finite nonnegative background required")
    grid = geometry(divisions)
    B = np.zeros((len(grid["nodes_m"]),)*2)
    for face in grid["faces"]["x+"]:
        B[np.ix_(face, face)] += coefficient*5e-5/divisions**2*(1+np.eye(3))/12
    return B


def integrate(divisions=2, background=4000., method="DOP853", rtol=1e-7, max_step=.1):
    if not 1e-12 <= rtol <= .01 or not 0 < max_step < np.inf:
        raise ValueError("check relative tolerance and maximum step")
    base = background_matrix(divisions, background)
    mechanics, P, volume, H = dense_coupon(nodal=True, divisions=divisions)
    capacity = heat_capacity(P, volume, "lumped")

    def rhs(t, state):
        rise = state[:-1]
        _, contact, _, ds = mechanics(rise, nodal_tangent=True)
        weight = volume*2e-5*(300+P@rise)
        effective = capacity+P.T@(weight[:, None]*ds)
        heat = (base+contact)@(20-rise)
        return np.r_[np.linalg.solve(effective, heat-H@rise), heat.sum()]

    def crossing(t, state):
        return mechanics(state[:-1], return_gap=True)

    result = solve_ivp(rhs, (0., 2.5), np.zeros(len(base)+1), method=method, events=crossing,
                       rtol=rtol, atol=rtol*.01, max_step=max_step)
    if not result.success:
        raise RuntimeError(result.message)
    end = result.y[:, -1]
    _, contact, area = mechanics(end[:-1])
    return dict(divisions=divisions, method=method, rtol=rtol, max_step_s=max_step,
                background_W_m2K=background, evaluations=result.nfev,
                crossings_s=result.t_events[0].tolist(), end_force_N=float(contact.sum()/.01),
                end_area_m2=area, inward_J=float(end[-1]), end_K=(300+end[:-1]).tolist())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--divisions", type=int, default=2)
    p.add_argument("--background", type=float, default=4000.)
    p.add_argument("--method", choices=("DOP853", "Radau"), default="DOP853")
    p.add_argument("--rtol", type=float, default=1e-7)
    p.add_argument("--max-step", type=float, default=.1)
    print(json.dumps(integrate(**vars(p.parse_args())), allow_nan=False))
