"""Update partner pressure and slip for heating and thermal expansion."""
import json

import numpy as np

from .shoe_strip_cross import partition
from .shoe_strip_path import path


def compare(repartner=True, alpha_per_K=1e-6, bins=1, clip_partner=False):
    cuts = partition((1, 2), 1)
    run = path(2, bins, level=0, force_level=0, fronts=cuts, force_fronts=cuts,
               sample_normal=True, platen=dict(E_Pa=7e9, alpha_per_K=alpha_per_K),
               local=True, repartner=repartner, clip_partner=clip_partner, report_slip=True)
    heat = [s["heat"] for s in run["segments"]]
    residual = max(abs(v) for r in heat for b in r["local"]["bins"]
                   for side in ("shoe", "platen") for v in b[side]["residual_J"])
    return dict(repartner=repartner, clip_partner=clip_partner, alpha_per_K=alpha_per_K, bins=bins,
                converged=run["converged"], trace=run["trace"],
                coldest_rise_K=float(np.min(heat[-1]["platen_rise_K"])),
                max_abs_residual_J=residual,
                uncovered_J=sum(r["uncovered_J"] for r in heat),
                uncovered_J_K=sum(r["uncovered_J_K"] for r in heat))


if __name__ == "__main__":
    for mode in (False, True):
        print(json.dumps(compare(mode), allow_nan=False), flush=True)
