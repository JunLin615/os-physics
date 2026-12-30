"""Compare the sparse solve to exact projection on the same stored inputs."""
import json

from os_physics.thermal_overlap import solve
from .layer_rational import affine, grids


if __name__ == "__main__":
    for label, a, b in grids():
        values = affine(a)
        for fit in (False, True):
            u, v = [solve(a, b, values, 1e6, fit=fit, rational_clip=True, exact_moments=True,
                          exact_projection=mode) for mode in (False, True)]
            print(json.dumps(dict(grid=label, fit=fit, sparse_J=u["difference_J"],
                                  exact_J=v["difference_J"], **v["projection_audit"],
                                  max_change_K=max(abs(x-y) for x, y in zip(u["rise_K"], v["rise_K"]))),
                             allow_nan=False), flush=True)
