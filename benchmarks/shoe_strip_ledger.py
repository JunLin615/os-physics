"""Compare friction and redistribution at the most strongly cooling platen node."""
import json

import numpy as np

from .shoe_strip_cross import partition
from .shoe_strip_path import path


def study(steps=2, bins=2, alpha_per_K=1e-6, share=.5):
    cuts = partition((1, 2), 1)
    run = path(steps, bins, force_level=0, fronts=cuts, force_fronts=cuts,
               platen=dict(E_Pa=7e9, alpha_per_K=alpha_per_K), local=True, share=share)
    records = [s["heat"]["local"] for s in run["segments"]]
    rows = [b for r in records for b in r["bins"]]
    temperatures = [r["platen"]["end_K"] for r in rows]
    i = int(np.argmin(temperatures[-1]))
    peak = max(abs(v) for r in rows for side in ("shoe", "platen") for v in r[side]["residual_J"])
    return dict(steps=steps, bins=bins, alpha_per_K=alpha_per_K, shoe_share=share,
                converged=run["converged"], trace=run["trace"][-1],
                max_abs_residual_J=peak, platen_node=i, yz_m=records[0]["platen_yz_m"][i],
                history=[dict(time_s=(j+1)*.001/len(rows),
                              **{k: v[i] for k, v in r["platen"].items()})
                         for j, r in enumerate(rows)])


if __name__ == "__main__":
    for bins in (1, 2):
        print(json.dumps(study(bins=bins), allow_nan=False), flush=True)
