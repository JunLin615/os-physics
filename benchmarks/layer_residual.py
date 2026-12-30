"""Audit the binary projected field independently of the floating heat ledger."""
import json

from os_physics.thermal_overlap import solve
from .layer_rational import affine, grids


if __name__ == "__main__":
    for label, a, b in grids():
        for fit in (False, True):
            out = solve(a, b, affine(a), 1e6, fit=fit, rational_clip=True, exact_moments=True)
            print(json.dumps(dict(grid=label, fit=fit, difference_J=out["difference_J"],
                                  **out["projection_audit"]), allow_nan=False), flush=True)
