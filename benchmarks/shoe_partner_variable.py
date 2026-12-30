"""Hold or vary the release rate and exchange separately on identical bins."""
import json

import numpy as np

from .shoe_partner_steps import advance
from .shoe_partner_temperature import clipped, crossing, layout, sources


def compare(rows, bins=4, order=4, share=.5):
    if type(bins) is not int or bins < 1 or len(rows) < 2:
        raise ValueError("positive bin count and at least one leg required")
    x, _, C, K, ids = layout(rows)
    dt = .001/bins
    bank = []
    for j in range(2, len(rows)+1):
        r = sources(rows[:j], bins=bins, share=share)
        Q = np.zeros((bins, len(C)))
        Q[:, ids] = np.column_stack([r["shoe_bins_J"], r["platen_bins_J"]])
        defect = Q.sum(axis=0)[ids]-np.r_[r["shoe_J"], r["platen_J"]]
        G = np.zeros((bins, len(C), len(C)))
        for k, block in enumerate(G):
            block[np.ix_(ids, ids)] = .01*clipped(rows[:j], order, interval=(k/bins, (k+1)/bins))
        bank.append((Q, G, float(abs(defect).max())))
    cases = {}
    for heat, contact in ((False, False), (True, False), (False, True), (True, True)):
        old = np.zeros(len(C))
        outgoing = residual = 0.
        for Q, G, _ in bank:
            for q, g in zip(Q, G):
                load = q if heat else Q.mean(axis=0)
                operator = g if contact else G.mean(axis=0)
                T, mean = advance(C, K, operator, load, dt, old)
                flow = dt*(operator @ mean)
                outgoing += float(flow[:len(x)].sum())
                error = C*(T-old)+dt*(K @ mean)+flow-load
                residual = max(residual, float(abs(error).max()))
                old = T
        key = ("both" if contact else "heat") if heat else ("contact" if contact else "fixed")
        cases[key] = dict(shoe_out_J=outgoing, max_residual_J=residual,
                          shoe_K=T[:len(x)].tolist(), platen_K=T[len(x):].tolist())
    return dict(bins=bins, order=order, share=share, cases=cases,
                max_nodal_source_change_J=max(d for _, _, d in bank),
                leg_heat_J=[q.sum(axis=1).tolist() for q, _, _ in bank])


if __name__ == "__main__":
    data = crossing(0, reentry="carried")
    for n in (2, 4, 8):
        print(json.dumps(compare(data, n), allow_nan=False), flush=True)
