"""Compare full and condensed P1 mechanics inside the independent cooling ODE."""
import json
from time import perf_counter

import numpy as np

from .shoe_restart import coupon, reference


def study(shape):
    model, node = coupon(*shape)
    mesh = model["structure"]
    x = np.asarray(mesh["nodes_m"])
    free = (x[:, 1] > 0) & (x[:, 1] < .01)
    record = dict(shape=shape, full_dofs=3*int(free.sum()),
                  condensed_dofs=int((free & (x[:, 0] == .02)).sum()))
    values = []
    for flag in (False, True):
        t = perf_counter()
        try:
            r = reference(mesh, gap_m=5.15e-6, watch=node, condensed=flag)
            values.append(np.array(r["signed_pressure_Pa"]))
            row = dict(heat_J=r["heat_J"], compression_N=r["compression_N"],
                       watch_Pa=r["signed_pressure_Pa"][r["nodes"].index(node)],
                       evaluations=r["evaluations"], switch_s=r["switch_s"])
        except (RuntimeError, np.linalg.LinAlgError) as exc:
            row = dict(unresolved=str(exc))
        record["condensed" if flag else "full"] = dict(row, elapsed_s=perf_counter()-t)
    if len(values) == 2:
        record["max_difference_Pa"] = float(abs(values[0]-values[1]).max())
    return record


if __name__ == "__main__":
    for shape in [(2, 2, 1), (4, 4, 2), (6, 4, 2)]:
        print(json.dumps(study(shape)), flush=True)
