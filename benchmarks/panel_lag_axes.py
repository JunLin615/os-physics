"""Resolve cancellation between aligned axial and transverse probe refinements."""
import argparse
import json

import numpy as np
from scipy.fft import dct, dst

from .panel_layer_null import _weights
from .probe_depth_witness import study
from .probe_lag_transfer import exposure


def axes(nx, ny, denominator, outer):
    """Fixed/free and free/free cell modes, with exact strip overlaps."""
    if min(nx, ny) < 2 or denominator < 1 or nx % (2*denominator) or ny % 20:
        raise ValueError("align both half layers and both strip boundaries")
    depth = 1/denominator
    x = .4*(nx*np.sin((np.arange(nx)+.5)*(np.pi/(2*nx))))**2
    y = .4*(ny*np.sin(np.arange(1, ny, 2)*(np.pi/(2*ny))))**2
    source = np.zeros(nx)
    source[-(nx//denominator):] = 1/(.01*depth*1e6)
    sensor = ((1-outer)*_weights(nx, 1-depth, 1-.5*depth)
              +outer*_weights(nx, 1-.5*depth, 1.))
    axial = dst(source, type=4, norm="ortho")*dst(sensor, type=4, norm="ortho")
    # Antisymmetric forcing excites only the odd cosine modes.
    flux = 2e4*((np.arange(ny)+.5)/ny-.5)
    lateral = dct(flux, norm="ortho")[1::2]*dct(_weights(ny, .55, .95), norm="ortho")[1::2]
    return x, y, axial, lateral


def evaluate(witness, nx, ny, denominator):
    if .01/denominator != witness["depth_m"]:
        raise ValueError("keep witness and grid depth equal")
    x, y, axial, lateral = axes(nx, ny, denominator, witness["outer_weight"])
    paths = {t[key]: 0. for t in witness["trials"] for key in ("fast_s", "slow_s")}
    for start in range(0, len(y), 8):
        band = slice(start, start+8)
        rate = x+y[band, None]
        steady = axial*lateral[band, None]/rate
        for tau in paths:
            on, off = exposure(rate, tau)
            paths[tau] += float((steady*(on-off)).sum())
    rows = []
    for point in witness["trials"]:
        rise = .75*paths[point["fast_s"]]+.25*paths[point["slow_s"]]
        rows.append(dict(rise_K=rise, sign=int(np.sign(rise-witness["limit_K"])),
                         difference_K=rise-point["rise_K"]))
    return rows


def patch(witness, nx, ny, denominator):
    if "unresolved" in witness:
        return witness
    grids = [dict(nx=a, ny=b, trials=evaluate(witness, a, b, denominator))
             for a, b in ((nx, ny), (2*nx, ny), (nx, 2*ny), (2*nx, 2*ny))]
    changes = []
    for i in range(len(witness["trials"])):
        a, x, y, xy = [g["trials"][i]["rise_K"] for g in grids]
        changes.append(dict(axial_K=x-a, transverse_K=y-a, both_K=xy-a,
                            mixed_K=(xy-x)-(y-a)))
    return dict(witness=witness, grids=grids, changes=changes)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--nx", type=int, default=1408)
    p.add_argument("--ny", type=int, default=60)
    p.add_argument("--denominator", type=int, default=64)
    p.add_argument("--outer", type=float, default=.75)
    p.add_argument("--limit", type=float, default=.4772665)
    p.add_argument("--levels", type=int, default=6)
    a = p.parse_args()
    w = study(a.limit, a.outer, a.denominator, levels=a.levels)
    print(json.dumps(patch(w, a.nx, a.ny, a.denominator), allow_nan=False))
