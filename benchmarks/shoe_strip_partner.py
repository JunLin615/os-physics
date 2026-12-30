"""Compare fixed and updated mechanical partners at the same shoe material points."""
import json

import numpy as np

from .shoe_strip_balance import stroke
from .shoe_strip_cross import partition
from .shoe_strip_ramp import _point


def compare(level=0, shifts_m=(0., -.04e-6, .04e-6, .12e-6), diagonal=False, clip_partner=False):
    cuts = [[-.001, .999, -1.001, -.001]] if diagonal else partition((1, 2), 1)
    options = dict(level=level, force_fronts=cuts, entry=True, ramp=True,
                   sample_normal=True, platen=dict(E_Pa=7e9),
                   rock_rad=np.r_[-2e-5, np.linspace(2e-5, -2e-5, len(shifts_m)-1)])
    if diagonal:
        options.update(lifts_m=np.full(len(shifts_m), -.5e-6))
    fixed = stroke(shifts_m, **options)
    rows = stroke(shifts_m, **options, repartner=True, clip_partner=clip_partner)
    p = np.array([r["partner"]["signed_Pa"] for r in rows])
    t = np.array([r["partner"]["trial_Pa"] for r in rows])
    faces = np.array([r["partner"]["face"] for r in rows])
    area = np.array(rows[0]["partner"]["area_m2"])
    losses = np.zeros(len(rows)-1)
    error = 0.
    for i, w in enumerate(area):
        energy, shear, _ = _point(p[:, i], t[:, i], .2, 1e12)
        losses += w*energy.sum(axis=1)
        error = max(error, float(np.linalg.norm(shear-rows[-1]["partner"]["shear_Pa"][i])))
    active = (p[:-1] > 0) & (p[1:] > 0)
    return dict(diagonal=diagonal, clip_partner=clip_partner, level=level, points=len(area), shifts_m=list(shifts_m),
                active_changes=np.count_nonzero(active & (np.diff(faces, axis=0) != 0), axis=1).tolist(),
                changes=np.count_nonzero(np.diff(faces, axis=0), axis=1).tolist(),
                resultant_cap_exceeded=any(r["cap_margin_N"] < 0. for r in rows),
                cap_margin_N=[r["cap_margin_N"] for r in rows],
                clipped=[r["partner"]["clipped"] for r in rows],
                max_shear_replay_Pa=error, interval_J=losses.tolist(),
                fixed_N=[r["force_N"] for r in fixed], updated_N=[r["force_N"] for r in rows],
                max_force_defect_N=max(float(np.linalg.norm(np.add(r["force_N"],
                    np.sum(r["partner"]["reaction_N"], axis=0)))) for r in rows),
                pair_exceeded=any(r["pair_exceeded"] for r in rows))


if __name__ == "__main__":
    for k in (0, 1):
        print(json.dumps(compare(k), allow_nan=False), flush=True)
    print(json.dumps(compare(0, (0., 20e-6, 0.), True), allow_nan=False))
