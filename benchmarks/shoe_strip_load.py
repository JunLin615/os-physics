"""Refine the elastic load along depth, cross-strip and longitudinal directions."""
import json

import numpy as np

from .shoe_strip_balance import stroke
from .shoe_strip_local import _project


def compare(shape, grade=True, level=1):
    if len(shape) != 3 or any(type(n) is not int or n < 1 for n in shape):
        raise ValueError("three positive brick counts required")
    fractions = None
    if grade:
        fractions = dict(x=1-np.linspace(1., 0., shape[0]+1)**2,
                         y=np.linspace(0., 1., shape[1]+1)**2)
    row, = stroke([0.], shape=shape, axis_fractions=fractions, level=level)
    local = _project(row, 128, 24, .001)
    return dict(shape=shape, grade=grade, **local, force_N=row["force_N"],
                closed_m2=row["shear"]["closed_m2"], margin_N=row["cap_margin_N"],
                residual_N=row["residual_N"][-1])


if __name__ == "__main__":
    print(json.dumps(compare([4]*3, False), allow_nan=False))
    for shape in ([4, 4, 4], [8, 4, 4], [4, 8, 4], [4, 4, 8], [8, 8, 4], [8, 8, 8]):
        try:
            print(json.dumps(compare(shape), allow_nan=False))
        except RuntimeError as exc:
            print(json.dumps(dict(shape=shape, unresolved=str(exc))))
