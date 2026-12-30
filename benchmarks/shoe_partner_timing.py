"""Separate the heat and conductance changes at each net balance."""
import json

import numpy as np

from .shoe_partner_release import balance
from .shoe_partner_steps import advance
from .shoe_partner_temperature import clipped, crossing, layout, sources


def compare(rows, coarse=4, order=4):
    """Double bins per leg. Lift each coarse bin onto two fine bins."""
    if type(coarse) is not int or coarse < 1 or len(rows) < 2:
        raise ValueError("positive coarse count and at least one leg required")
    x, _, C, K, ids = layout(rows)
    n = len(x)
    fine = 2*coarse
    dt = .001/fine

    def bank(bins):
        heat, contact = [], []
        for j in range(2, len(rows)+1):
            r = sources(rows[:j], share=.5, bins=bins, projected=True)
            for k in range(bins):
                Q = np.zeros(len(C))
                Q[ids] = 2*np.r_[r["shoe_bins_J"][k], r["moving_platen_bins_J"][k]]
                G = np.zeros_like(K)
                G[np.ix_(ids, ids)] = .01*clipped(rows[:j], order, interval=(k/bins, (k+1)/bins))
                heat.append(Q)
                contact.append(G)
        return np.array(heat), np.array(contact)

    def solve(heat, contact):
        endpoints = []
        residual = 0.
        for share in (0., 1.):
            old = np.zeros(len(C))
            flow = np.zeros(n)
            for q, G in zip(heat, contact, strict=True):
                load = q.copy()
                load[:n] *= share
                load[n:] *= 1-share
                T, mean = advance(C, K, G, load, dt, old)
                exchanged = dt*(G @ mean)
                flow += exchanged[:n]
                error = C*(T-old)+dt*(K @ mean)+exchanged-load
                residual = max(residual, float(abs(error).max()))
                old = T
            endpoints.append(flow)
        a, b = endpoints
        if not a.sum() < 0. < b.sum():
            raise ArithmeticError("balance not bracketed by opposite endpoint signs")
        q = -a.sum()/(b-a).sum()
        return dict(share=float(q), per_node_J=((1-q)*a+q*b).tolist(),
                    slope_J=(b-a).tolist(), max_nodal_residual_J=residual)

    A, B = bank(coarse)
    A = A.repeat(2, axis=0)/2
    B = B.repeat(2, axis=0)
    F, G = bank(fine)

    def paired(values):
        mid = (values[::2]+values[1::2])/2
        return mid.repeat(2, axis=0)

    cases = dict(coarse=solve(A, B), heat=solve(F, B), contact=solve(A, G),
                 fine=solve(F, G), totals=solve(paired(F), B), paired=solve(paired(F), paired(G)))
    def values(key):
        return np.array(cases[key]["per_node_J"])
    interaction = values("fine")-values("heat")-values("contact")+values("coarse")
    # Fix the original coarse contact blocks and nodal totals from
    # the fine pairs. Vary only the release times inside each pair.
    limits = balance(C, K, B[::2], F[::2]+F[1::2], 2*dt,
                     np.array(cases["totals"]["slope_J"]))
    return dict(coarse=coarse, order=order, cases=cases, interaction_J=interaction.tolist(),
                totals_change_J=(values("totals")-values("coarse")).tolist(),
                release_change_J=(values("heat")-values("totals")).tolist(),
                release=limits)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--coarse", nargs="+", type=int, default=[4])
    args = parser.parse_args()
    data = crossing(0, reentry="carried")
    for count in args.coarse:
        print(json.dumps(compare(data, count), allow_nan=False), flush=True)
