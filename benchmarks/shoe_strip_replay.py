"""Replay the return stroke after changing the material triangulation."""
import json

import numpy as np

from os_physics.contact_replay import remesh
from .shoe_strip_balance import stroke


def compare(source=1, target=2, level=1):
    # Hold the prescribed motion fixed. Feed the new endpoint from
    # its own solution to isolate the effect of replacing its history.
    def path(n):
        return stroke([0., -.04e-6, .12e-6], n, 1, lifts_m=[0., .06e-6, 0.],
                      entry=True, ramp=True)

    old = path(source)
    new = path(target)
    end = new[-1]

    def evaluate(rows):
        a = rows[0]
        return remesh(a["yz_m"], a["local_faces"], ["shoe"]*len(a["local_faces"]),
                      [(r["signed_Pa"], r["trial_Pa"]) for r in rows[:-1]],
                      end["yz_m"], end["local_faces"], ["shoe"]*len(end["local_faces"]),
                      end["signed_Pa"], end["trial_Pa"], end["mu"], 1e12, level)

    mapped = evaluate(old)
    control = evaluate(new)
    if "unresolved" in mapped or "unresolved" in control:
        return dict(mapped=mapped, control=control, unresolved="check coverage")
    return dict(source=source, target=target, level=level,
                pair_exceeded=any(r["pair_exceeded"] for r in old+new),
                old_closed_m2=old[1]["shear"]["closed_m2"],
                final_closed_m2=mapped["closed_m2"], pieces=mapped["pieces"],
                mapped_loss_J=mapped["loss_J"], control_loss_J=control["loss_J"],
                history_change_N=np.subtract(mapped["force_N"], control["force_N"]).tolist(),
                control_change_N=np.subtract(control["force_N"], end["force_N"][1:]).tolist())


if __name__ == "__main__":
    for n in (0, 1, 2):
        print(json.dumps(compare(level=n), allow_nan=False))
