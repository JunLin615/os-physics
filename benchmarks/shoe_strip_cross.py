"""Cross pressure and tangential motion on fixed cold-front quadrature."""
import json
import math

import numpy as np

from .shoe_strip_balance import stroke
from .shoe_strip_path import path
from .shoe_strip_transfer import replay


def partition(steps, force_level):
    cuts = []
    for n in steps:
        rows = stroke(np.r_[0., np.linspace(-.04e-6, .12e-6, n+1)], level=force_level,
                      entry=True, ramp=True, rock_rad=np.r_[-2e-5, np.linspace(2e-5, -2e-5, n+1)])
        cuts.extend(r["signed_Pa"] for r in rows)
    return np.unique(cuts, axis=0)


def cross(pressure, motion, bins, level, fronts, share):
    """Frozen histories. Recompute the Coulomb return on each mixed path."""
    steps = len(pressure)-2
    rows = [dict(p, trial_Pa=m["trial_Pa"]) for p, m in zip(pressure, motion, strict=True)]
    shoe, plate = 0., 10.
    records = []
    for j in range(2, len(rows)):
        heat = replay(rows[:j+1], bins, level, fronts=fronts, duration_s=.001/steps,
                      slip=True, fields=True, share=share, shoe_K=shoe, platen_K=plate)
        shoe, plate = heat["shoe_rise_K"], heat["platen_rise_K"]
        records.append(heat)

    def total(key):
        return math.fsum(r[key] for r in records)

    result = {key: total(key) for key in ("work_J", "shoe_out_J", "shoe_storage_J",
                                         "platen_storage_J", "uncovered_J", "uncovered_J_K")}
    result.update(normal_impulse_N_s=total("target_J_K")/.01,
                  face_mean_slip_chord_m=total("slip_chord_integral_m3")/1e-4,
                  heat_defect_J=total("work_J")-total("uncovered_J")
                  -total("shoe_storage_J")-total("platen_storage_J"))
    return result


def compare(steps=(1, 2), bins=2, level=0, force_level=1, share=.5):
    if (not steps or type(bins) is not int or bins <= 0
            or any(type(n) is not int or n <= 0 or bins % n for n in steps)):
        raise ValueError("each mechanical count must divide total thermal bins")
    fronts = partition(steps, force_level)
    result = []
    for n in steps:
        history = {}
        run = path(n, bins//n, force_level=force_level, level=level, fronts=fronts,
                   capture=history, share=share)
        cases = {p+"_"+m: cross(history[p], history[m], bins//n, level, fronts, share)
                 for p in history for m in history}
        a, b = cases["cold_cold"], cases["cold_live"]
        c, d = cases["live_cold"], cases["live_live"]
        effects = {}
        for k in ("normal_impulse_N_s", "face_mean_slip_chord_m", "work_J",
                  "shoe_out_J", "shoe_storage_J", "platen_storage_J"):
            effects[k] = dict(pressure=c[k]-a[k], motion=b[k]-a[k],
                              interaction=(d[k]-c[k])-(b[k]-a[k]), total=d[k]-a[k])
        result.append(dict(steps=n, converged=run["converged"], trace=run["trace"],
                           pressure_motion=cases, effects=effects))
    return dict(bins=bins, level=level, share=share, force_level=force_level, cuts_Pa=fronts.tolist(),
                runs=result)


if __name__ == "__main__":
    print(json.dumps(compare(), allow_nan=False))
