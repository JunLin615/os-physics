"""Integrate sliding strips over a translating square without material samples."""
import argparse
import json

import numpy as np

from os_physics import mesh
from .shoe_partner_steps import advance
from .shoe_partner_temperature import clipped, layout


L = .01  # m
CAP = 2e5  # Pa
YIELD = CAP/1e12  # m
GAUSS = .5+np.array([-1., 1.])/(2*np.sqrt(3.))


def _weights(y):
    """Average P1 square test functions across z, diagonal y=z."""
    s = y/L
    return .5*np.array([1-s*s, s*s, (1-s)**2, 2*s-s*s])


def strip(distance, lo, hi, returning, reset):
    """Integrate C dy dz du times either body's shape on the sliding region.

    u is current platen offset, increasing outbound and decreasing back.
    Split at each onset. Each y limit is affine in u, so two Gauss points
    per coordinate integrate the resulting cubic exactly in real arithmetic.
    """
    result = np.zeros((2, 4))

    def patch(a, b, start, stop):
        if b <= a:
            return
        for u in a+(b-a)*GAUSS:
            left = start(u)
            width = stop-left
            for y in left+width*GAUSS:
                result[:] += (CAP*L*(b-a)*width/4)*np.array([_weights(y), _weights(y-u)])

    if returning:
        # Material y>=distance stays in contact. Others must first
        # return under the edge and then unload or restart from zero.
        patch(lo, min(hi, distance-2*YIELD), lambda u: distance, L)
        delay = YIELD if reset else 2*YIELD
        patch(lo, min(hi, distance-delay), lambda u: u+delay, distance)
    else:
        patch(max(lo, YIELD), hi, lambda u: u, L)
    return result


def motion(distance, law):
    grid = mesh.solve([1, 1, 1], [.02, L, L], "shoe")
    nodes = np.unique(grid["faces"]["x+"])
    yz = np.array(grid["nodes_m"])[nodes, 1:]
    if not np.array_equal(yz, [[0., 0.], [L, 0.], [0., L], [L, L]]):
        raise ValueError("expected z-major corner order")
    shoe = np.column_stack([np.full(4, 1e-6), yz])
    return [dict(shape=[1]*3, nodes=nodes.tolist(), local_faces=[[0, 1, 3], [0, 3, 2]],
                 yz_m=yz.tolist(), mu=.2, partner=dict(
                     shoe_xyz_m=shoe, platen_xyz_m=shoe+[-1e-6, shift, 0.],
                     resident=dict(level=0, reentry=law, steps=1),
                     kn_Pa_m=1e12, kt_Pa_m=1e12))
            for shift in (0., distance, 0.)]


def study(distance=.002, bins=2, share=.8723134332533325):
    if (not 0. < distance <= L or type(bins) is not int or bins < 1 or not 0. <= share <= 1.):
        raise ValueError("stroke in (0, .01] m, positive bins and unit interval share required")
    rows = motion(distance, "reset")
    x, _, C, K, ids = layout(rows)
    dt = .001/bins
    cases = {}
    for law in ("reset", "carried"):
        old = np.zeros(len(C))
        history = []
        for j in (0, 1):
            for k in range(bins):
                i = bins-k-1 if j else k
                loads = strip(distance, distance*i/bins, distance*(i+1)/bins, j, law == "reset")
                q = np.zeros(len(C))
                q[ids] = np.r_[share*loads[0], (1-share)*loads[1]]
                G = np.zeros_like(K)
                G[np.ix_(ids, ids)] = .01*clipped(rows[:j+2], 4, interval=(k/bins, (k+1)/bins))
                T, mean = advance(C, K, G, q, dt, old)
                flow = dt*(G @ mean)
                residual = C*(T-old)+dt*(K @ mean)+flow-q
                history.append(dict(source_J=q.tolist(), end_K=T.tolist(), work_J=float(q.sum()),
                                    shoe_out_J=float(flow[:len(x)].sum()),
                                    residual_J=float(abs(residual).max())))
                old = T
        cases[law] = dict(history=history, work_J=sum(h["work_J"] for h in history),
                          shoe_out_J=sum(h["shoe_out_J"] for h in history))
    return dict(distance_m=distance, bins=bins, share=share, swept_m2=L*distance, cases=cases,
                reset_minus_carried={k: cases["reset"][k]-cases["carried"][k]
                                     for k in ("work_J", "shoe_out_J")})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--distance", type=float, default=.002)
    parser.add_argument("--bins", type=int, default=2)
    parser.add_argument("--share", type=float, default=.8723134332533325)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
