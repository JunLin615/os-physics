"""Use synthetic holdouts to check identifiability of the shielded source split."""
import argparse
import json

from os_physics.panel_partition import solve
from .panel_patch import response
from .panel_transform import invert


def readings(ny, nz, direct, lost):
    f = response(ny, nz, (0., .5), to_bead=direct, rejected=lost)
    switch = invert(f, .1)
    return dict(mid=invert(f, .05), switch=switch, final=invert(f, .2)-switch)


def compare(ny, nz, reference, allowance):
    if not 0 <= allowance < float("inf"):
        raise ValueError("give finite nonnegative reading allowance")
    pure = [readings(ny, nz, *split) for split in ((0., 0.), (1., 0.), (0., 1.))]
    rows = {k: [p[k] for p in pure] for k in reference}
    bounds = {}
    for k in ("switch", "final", "mid"):
        bounds[k] = [reference[k]-allowance, reference[k]+allowance]
        yield dict(ny=ny, nz=nz, allowance_K=allowance, target_K=reference,
                   **solve(source="synthetic rise, edge half, 10% direct and 5% rejected",
                           responses_K=rows, observations_K=bounds))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--ny", type=int, default=32)
    p.add_argument("--nz", type=int, nargs="+", default=[1, 8])
    p.add_argument("--allowance", type=float, default=.0005)
    a = p.parse_args()
    reference = readings(64, 16, .1, .05)
    for nz in a.nz:
        for row in compare(a.ny, nz, reference, a.allowance):
            print(json.dumps(row, allow_nan=False), flush=True)
