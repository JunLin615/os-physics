"""Enclose swept contact area and departure from the initial shoe tangent."""
import argparse
import json

import numpy as np

from .fixture_front_motion import _positive
from .fixture_initial_ramp import prepare
from .fixture_mass_rk import model
from .fixture_pressure import _children, _controls
from .fixture_transfer import SIZE


def active(grid, depth):
    """Bracket positive area in m² for the continuous P2 shoe trace."""
    grid = np.asarray(grid, float)
    p = (len(grid)-1)//2 if grid.ndim == 2 else 0
    if (not p or grid.shape != (2*p+1, 4*p+1) or not np.isfinite(grid).all()
            or type(depth) is not int or depth < 0):
        raise ValueError("finite shoe grid and nonnegative depth required")
    return pieces(_controls(grid), depth).sum(axis=0)


def pieces(blocks, depth):
    """Active areas for equal-area Bernstein triangles covering the shoe."""
    count = len(blocks)
    ids = np.arange(count)
    scale = SIZE[0]*SIZE[1]/(10*count)
    resolved = np.zeros((count, 2))
    children = _children()
    for level in range(depth+1):
        positive = blocks.min(axis=(1, 2)) >= 0.
        possible = blocks.max(axis=(1, 2)) > 0.
        resolved += scale*np.bincount(ids[positive & possible], minlength=count)[:, None]
        ids = ids[possible & ~positive]
        mixed = blocks[possible & ~positive]
        if not len(mixed):
            return resolved
        if level == depth:
            v = mixed.diagonal(axis1=1, axis2=2)
            # Barycentric products off the diagonal sum to at most 2/3.
            deviation = mixed-.5*(v[:, :, None]+v[:, None, :])
            guard = (2/3)*abs(deviation).max(axis=(1, 2))[:, None]
            for i, values in enumerate((v-guard, v+guard)):
                resolved[:, i] += scale*np.bincount(ids, _positive(values), minlength=count)
            return resolved
        blocks = (children @ mixed[:, None] @ children.transpose(0, 2, 1)).reshape(-1, 3, 3)
        ids = ids.repeat(4)
        scale *= .25


def band(grid_m, width_m, depth, partitions=8):
    """Enclose the switchable set and the integral of the worst scalar remainder."""
    if (not 0 < width_m < np.inf or type(partitions) is not int or partitions < 1):
        raise ValueError("positive finite width and positive partition count required")
    grid_m = np.asarray(grid_m, float)
    areas = [np.zeros(2)]
    for width in np.linspace(0., width_m, partitions+1)[1:]:
        # A strictly positive penetration is active. At +width it may
        # open, at -width it cannot close with positive pressure.
        area = active(grid_m+width, depth)-active(grid_m-width, depth)[::-1]
        areas.append(area.clip(min=0.))
    # Layer cake for (width - |penetration|)_+, in metres times m².
    lo = sum(a[0] for a in areas[:-1])
    hi = sum(a[1] for a in areas[1:])
    return dict(width_m=width_m, switchable_m2=areas[-1].tolist(),
                envelope_N=(np.array([lo, hi])*1.e12*width_m/partitions).tolist())


def check(width_nm=.1, depth=6, partitions=8):
    run = prepare()
    if "unresolved" in run:
        return run
    operators = {}
    try:
        model(run, operators=operators)
    except ArithmeticError as exc:
        return dict(unresolved=str(exc), stage="initial")
    grid = operators["penetration_m"]
    return dict(depth=depth, partitions=partitions, active_m2=active(grid, depth).tolist(),
                **band(grid, width_nm*1.e-9, depth, partitions))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--width-nm", type=float, default=.1)
    parser.add_argument("--depth", type=int, default=6)
    parser.add_argument("--partitions", type=int, default=8)
    print(json.dumps(check(**vars(parser.parse_args())), allow_nan=False))
