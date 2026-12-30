"""A reversal small enough to preserve part of the strip's elastic memory."""
import json

import numpy as np

from .shoe_strip_balance import stroke


def compare(divisions=1, level=1, steps=1):
    if type(steps) is not int or steps < 1:
        raise ValueError("positive steps per leg required")
    outward = np.linspace(0., .12e-6, steps+1)
    shifts = np.r_[outward, outward[-2::-1]]
    rows = stroke(shifts, divisions, level)
    return dict(divisions=divisions, level=level, steps=steps,
                pair_exceeded=any(r["pair_exceeded"] for r in rows),
                min_cap_margin_N=min(r["cap_margin_N"] for r in rows),
                worst_residual_N=max(r["residual_N"][-1] for r in rows),
                turn_N=rows[steps]["force_N"], final_N=rows[-1]["force_N"],
                cycle_loss_J=sum(r["shear"]["loss_J"] for r in rows[1:]),
                stored_change_J=rows[-1]["shear"]["stored_J"]-rows[0]["shear"]["stored_J"])


if __name__ == "__main__":
    for n, level, steps in ((1, 0, 1), (1, 2, 1), (1, 4, 1), (1, 4, 2),
                            (1, 4, 4), (2, 3, 2), (4, 2, 2)):
        print(json.dumps(compare(n, level, steps), allow_nan=False))
