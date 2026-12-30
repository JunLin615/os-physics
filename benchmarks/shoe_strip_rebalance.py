"""Restart three histories on one fine mesh and rebalance the final ramp."""
import json

from os_physics import mesh
from .shoe_strip_balance import stroke
from .shoe_strip_factor import _strip
from .shoe_strip_roundtrip import _compress


def compare(coarse=1, fine=2, level=0, fixed=False, width_m=.001, pair_limit_m=3.05e-6,
            *, depth=None):
    if not 0 < width_m <= .01:
        raise ValueError("positive covered width required")
    if depth is None:
        depth = fine
    if (type(coarse) is not int or type(fine) is not int or type(depth) is not int
            or min(coarse, fine, depth) < 1 or fine % coarse or depth % (fine//coarse)):
        raise ValueError("positive nested counts required in all directions")
    shape = [depth, fine, fine]
    options = dict(shape=shape, entry=True, ramp=True, level=level, exchange_order=4, tolerance_K=1e-16,
                   fixed=fixed, relaxation=1. if fixed else .5, pair_limit_m=pair_limit_m)
    rows = stroke([.16e-6, .12e-6], rock_rad=[-2e-5, 2e-5],
                  durations_s=[.001]*2, **options)
    grid = mesh.solve(shape, [.02, .01, .01], "shoe")

    def solve(history):
        final, = stroke([.28e-6], rock_rad=[-2e-5], restart=history,
                        durations_s=[.001], **options)
        return dict(start_K=_strip(history[-1], width_m), end_K=_strip(final, width_m),
                    min_start_K=min(history[-1]["rise_K"]), min_end_K=min(final["rise_K"]),
                    force_N=final["force_N"], iterations=final["iterations"],
                    residual_N=final["residual_N"][-1], heat_error_K=final["heat_error_K"],
                    remap_defect_J=final["remap_defect_J"], heat_defect_J=final["heat_defect_J"],
                    pair_exceeded=final["pair_exceeded"], source_J=final["input_J"],
                    bath_J=final["bath_J"])

    return dict(depth=depth, fine=fine, coarse=coarse, fixed=fixed, level=level, width_m=width_m,
                pair_limit_m=pair_limit_m, original=solve(rows),
                averaged=solve(_compress(rows, grid, coarse)),
                projected=solve(_compress(rows, grid, coarse, True)))


if __name__ == "__main__":
    print(json.dumps(compare(), allow_nan=False))
