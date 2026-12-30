"""How much of the imposed positive power reaches the bead directly?"""
import argparse
import json

import numpy as np
from scipy.linalg import eigh

from .panel_bead_tensor import contact
from .panel_patch import covered_flux, response
from .panel_sink import network
from .panel_transform import invert


def compare(ny, nz, span, to_bead, rejected, order=20):
    """Keep the negative extraction outside the patch fixed at 0.25 W."""
    f = response(ny, nz, span, to_bead=to_bead, rejected=rejected)
    power = float(covered_flux(ny, nz, span)[0, 0])
    switch = invert(f, .1, order)
    return dict(ny=ny, nz=nz, depth=span, order=order, to_bead=to_bead, rejected=rejected,
                positive_solid_W=.25-(to_bead+rejected)*power, extraction_W=.25,
                direct_bead_W=to_bead*power, rejected_W=rejected*power,
                switch_K=switch, final_K=invert(f, .2, order)-switch)


def quadratic(nx, ny, to_bead, rejected):
    """Full depth Q2 check using a cut mass matrix applied to nodal flux."""
    if not (0 <= to_bead <= 1 and 0 <= rejected <= 1 and to_bead+rejected <= 1):
        raise ValueError("check deposition fractions")
    M, K, q = network(nx, ny, 1000., .002)
    strip = contact(ny)[:-1, :-1] @ np.linspace(-1., 1., 2*ny+1)
    q[-2-len(strip):-2] -= (to_bead+rejected)*strip
    q[-1] = to_bead*strip.sum()
    rate, modes = eigh(K, M)
    switch = modes[-1]*(modes.T @ q)*(-np.expm1(-.1*rate)/rate)
    return dict(nx=nx, ny=ny, depth=[0., 1.], to_bead=to_bead, rejected=rejected,
                net_W=float(q.sum()), switch_K=float(switch.sum()),
                final_K=float(switch @ np.exp(-.1*rate)))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--span", type=float, nargs=2, default=[0., 1.])
    p.add_argument("--ny", type=int, default=64)
    p.add_argument("--nz", type=int, default=1)
    p.add_argument("--quadratic", type=int, nargs=2)
    a = p.parse_args()
    if a.quadratic and a.span != [0., 1.]:
        p.error("quadratic control needs full depth")
    for direct, loss in ((0., 0.), (.1, 0.), (0., .1), (1., 0.), (0., 1.)):
        print(json.dumps(compare(a.ny, a.nz, a.span, direct, loss), allow_nan=False), flush=True)
        if a.quadratic:
            print(json.dumps(quadratic(*a.quadratic, direct, loss), allow_nan=False), flush=True)
