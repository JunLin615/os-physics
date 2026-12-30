"""Refine affine trial chords while freezing material samples and vertex motion."""
import json
import math

import numpy as np

from os_physics.contact_trace import trace
from .shoe_partner_work import crossing, sources


def stretch(steps):
    """Synthetic positive sliding direction under increasing pressure."""
    yz = np.array([[0., 0.], [1., 0.], [0., 1.]])
    plate = np.column_stack([np.zeros(3), yz])
    x = np.array([plate, plate*[1., 2., 1.]])
    state = trace(yz, [[0, 1, 2]], x, [[1., .3, .2], [2., .3, .2]],
                  [.35, .2], 1., 10., .2, reentry="carried", steps=steps)
    # c=.2(1+t), ds/dt=.3/(1+t)^2-.02. Friction work integrates
    # .06/(1+t)-.004(1+t). Chords trapezoidally integrate 1/(1+t).
    exact = .06*math.log(2.)-.006
    h = .5/steps
    bound = .06*h*h*2/12
    return dict(chords=2*steps, slip_m=state["slip_m"][0], shear_Pa=state["shear_Pa"],
                work_J_m2=state["loss_J_m2"][0], exact_J_m2=exact,
                difference_J_m2=state["loss_J_m2"][0]-exact, bound_J_m2=bound)


def compare(rows, counts=(1, 2, 4)):
    previous = None
    for steps in counts:
        r = sources(rows, steps=steps)
        yield dict(steps=steps, analytic=stretch(steps), work_J=r["work_J"],
                   mean_slip_m=r["mean_slip_m"], shear_difference_N=r["shear_difference_N"],
                   unresolved_cap_N=r["unresolved_cap_N"],
                   work_change_J=None if previous is None else r["work_J"]-previous)
        previous = r["work_J"]


if __name__ == "__main__":
    for result in compare(crossing(0, reentry="carried")):
        print(json.dumps(result, allow_nan=False), flush=True)
