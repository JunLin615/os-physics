"""Local sensitivity to removing only the full-span slip capacity excess."""
import argparse
from fractions import Fraction as Q
import json

import numpy as np

from os_physics.monitor_bracket import _round
from .shoe_partner_common_heat import compare
from .shoe_partner_conserved import _integers
from .shoe_partner_local_history import responses
from .shoe_segment_capacity import exceeds, excess_box, summarize


def gains(state):
    """Absolute gain for a nonnegative unit deposit at any node and age."""
    z,surface,modal = state
    if max(z) >= 1:
        raise ValueError("expected scaled growth below one")
    u,S = _integers(surface)
    f,T = _integers(modal)
    growth = 1/(1-max(Q(),Q(max(z))))
    return np.array([growth*Q(max(row),S*T) for row in abs(f) @ abs(u.T)],
                    dtype=object).reshape(-1,5)


def sensitivity(bank,pieces):
    """Work and heat are on one prescribed path. Bins follow leg order."""
    bounds = [[0,0] for leg in bank for _ in leg]
    for index,plate,piece in pieces:
        work = piece["work_J_m2"]
        heat = Q(plate)+Q(piece["shoe_J"])
        if not 0 <= index < len(bounds) or min(plate,piece["shoe_J"]) < 0 or work <= 0:
            raise ValueError("expected positive work and nonnegative heat in a known bin")
        if exceeds(work,piece["chord"],active=False):
            lo,hi = excess_box(work,heat,piece["chord"])
            bounds[index][0] += lo
            bounds[index][1] += hi
    total = np.full((len(bank),5),Q(),dtype=object)
    scale = 1 << 180
    step = 0
    for i,leg in enumerate(bank):
        for state in leg:
            if bounds[step][1]:
                gain = gains(state)
                if gain.shape != total[i:].shape:
                    raise ValueError("one block of five observations per remaining leg required")
                total[i:] += Q(bounds[step][1],scale)*gain
            step += 1
    return dict(removed_J=[[_round(Q(x,scale),sign) for x,sign in zip(pair,(-1,1))]
                           for pair in bounds],
                local_upper_K=[[_round(v) for v in row[:4]] for row in total],
                stored_upper_J=[_round(v) for v in total[:,4]])


def study(rows,depth=8,plane=2,bins=4,allocation=2,strip_order=6):
    capture = {}
    compare({"path":rows},bins=bins,allocation=allocation,strip_order=strip_order,
            cuts_m=(1e-5,2e-5,3e-5),plate_capture=capture,work_moments=True,chord_inputs=True)
    pieces = capture["path"]
    steps = 2*bins//(len(rows)-1)
    bank = responses(rows,depth,plane,steps,conserved=True)
    return dict(capacity=summarize(pieces),**sensitivity(bank,pieces))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path")
    for key,value in (("depth",8),("plane",2),("bins",4),("allocation",2),("strip-order",6)):
        parser.add_argument("--"+key,type=int,default=value)
    args = vars(parser.parse_args())
    with open(args.pop("path"),encoding="utf8") as f:
        print(json.dumps(study(json.load(f),**args),allow_nan=False))
