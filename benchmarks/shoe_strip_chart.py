"""Separate vertex-order sensitivity from the change in history mesh."""
import json

import numpy as np

from os_physics.contact_replay import remesh
from .shoe_strip_balance import stroke
from .shoe_strip_factor import _prolong


def compare(level=0, source=1, target=2):
    options = dict(entry=True, ramp=True, level=0, exchange_order=4, tolerance_K=1e-16)
    prior = stroke([.16e-6, .12e-6], source, rock_rad=[-2e-5, 2e-5], durations_s=[.001]*2, **options)
    control = stroke([.16e-6, .12e-6, .28e-6], target, rock_rad=[-2e-5, 2e-5, -2e-5],
                   durations_s=[.001]*3, **options)
    final = control[-1]

    def replay(rows, turn, canonical):
        old = rows[0]
        a = np.roll(old["local_faces"], turn, axis=1)
        b = np.roll(final["local_faces"], -turn, axis=1)
        result = remesh(old["yz_m"], a, ["shoe"]*len(a),
                        [(r["signed_Pa"], r["trial_Pa"]) for r in rows],
                        final["yz_m"], b, ["shoe"]*len(b),
                        final["signed_Pa"], final["trial_Pa"], .2, 1e12, level, canonical=canonical)
        if "unresolved" in result:
            raise RuntimeError(result["unresolved"])
        return dict(total_J=result["loss_J"]+result["opening_loss_J"], force_N=result["force_N"])

    mapped = _prolong(prior, target)
    return dict(level=level, source=source, target=target,
                pair_exceeded=any(r["pair_exceeded"] for r in prior+control),
                controls=[dict(canonical=flag, turn=turn, direct=replay(prior, turn, flag),
                               prolong=replay(mapped, turn, flag))
                          for flag in (False, True) for turn in range(3)])


if __name__ == "__main__":
    for k in (0, 1):
        print(json.dumps(compare(k), allow_nan=False))
