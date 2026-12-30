"""Moving strip heat with analytic half-space normal and four surface nodes."""
import argparse
import json

import numpy as np
from scipy.linalg import block_diag, eigh
from scipy.special import erf

from .shoe_partner_square_time import L, YIELD, conductance, extra


def modes(lateral=True, consistent=False):
    """P1 surface triangle diffusion with lumped or consistent area."""
    area = L**2/6*np.diag([2., 1., 1., 2.])
    if consistent:
        area = L**2/24*np.array([[4., 1., 1., 2.], [1., 2., 0., 1.],
                                 [1., 0., 2., 1.], [2., 1., 1., 4.]])
    diffusion = .5e-5*np.array([[2., -1., -1., 0.], [-1., 2., 0., -1.],
                                [-1., 0., 2., -1.], [0., -1., -1., 2.]])
    rates, V = eigh(diffusion if lateral else np.zeros_like(diffusion), area)
    rates[0] = 0.  # uniform insulated mode
    return rates, V


def response(lag, rates):
    """Modal unit-step responses in K m²/W, shoe then plate."""
    t = np.asarray(lag)[..., None]
    lam = np.asarray(rates)
    if lam.ndim != 1 or lam.size == 0 or lam.size%2:
        raise ValueError("equal shoe and plate mode counts required")
    n = lam.size//2
    # Evaluate zero-rate limits without dividing by zero.
    safe = np.where(lam > 0., lam, 1.)
    shoe = np.where(lam[:n] > 0., erf(np.sqrt(t*safe[:n]))/np.sqrt(safe[:n]),
                    2*np.sqrt(t/np.pi))/np.sqrt(10.*1e6)
    plate = np.where(lam[n:] > 0., -np.expm1(-t*safe[n:])/safe[n:], t)/1e3
    return np.concatenate([shoe, plate], axis=-1)


def study(bins=128, distance=.002, share=.8723134332533325, lateral=True, consistent=False):
    """Midpoint flux collocation on the return. Keep the platen lumped."""
    if (type(bins) is not int or bins < 1 or not 0. < distance <= L
            or not 0. <= share <= 1. or type(lateral) is not bool or type(consistent) is not bool):
        raise ValueError("positive bins, stroke in (0, .01] m, unit share and boolean controls required")
    a, U = modes(lateral, consistent)
    b, W = modes()
    rates = np.r_[a, b]
    V = block_diag(U, W)
    # Resolve both changes in the width of the extra sliding strip.
    times = .001*np.unique(np.r_[np.linspace(0., 1., bins+1),
                                 min(1., YIELD/distance), min(1., 2*YIELD/distance)])
    flux = np.zeros((len(times)-1, 8))
    out = work = defect = 0.
    for j, (left, right) in enumerate(zip(times, times[1:])):
        t = (left+right)/2
        u = (1-t/.001)*distance
        G = conductance(u)
        Q = (distance/.001)*extra(distance, u)*np.repeat([share, 1-share], 4)
        # Subtract step histories at bin ends. Include the current half
        # bin implicitly so that the 1/sqrt(lag) singularity is integrated.
        R = response(t-times[:j+1], rates)
        past = V @ ((R[:-1]-R[1:])*flux[:j]).sum(axis=0)
        H = (V*R[-1]) @ V.T
        surface = np.linalg.solve(np.eye(8)+H @ G, past+H @ Q)
        transfer = G @ surface
        flux[j] = V.T @ (Q-transfer)
        out += (right-left)*transfer[:4].sum()
        work += (right-left)*Q.sum()
        defect += (right-left)*abs(transfer.sum())
    R = response(times[-1]-times, rates)
    end = V @ ((R[:-1]-R[1:])*flux).sum(axis=0)
    return dict(bins=bins, intervals=len(flux), distance_m=distance, share=share,
                lateral=lateral, consistent=consistent, reset_minus_carried=dict(
                    end_surface_K=end.tolist(), work_J=float(work), shoe_out_J=float(out),
                    exchange_defect_J=float(defect)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bins", type=int, default=128)
    parser.add_argument("--distance", type=float, default=.002)
    parser.add_argument("--share", type=float, default=.8723134332533325)
    parser.add_argument("--normal-only", action="store_false", dest="lateral")
    parser.add_argument("--consistent", action="store_true")
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
