"""Compare reentry quadrature with a sliding square that has analytic yield lines."""
import json

import numpy as np

from .shoe_partner_work import sources


def study(reentry="carried", level=0, shift_m=.2, kt_Pa_m=10., *, split=False):
    """Unit square, 1 Pa held pressure and .2 Pa shear limit."""
    if (not 0. < shift_m < 1. or not 0. < kt_Pa_m < np.inf
            or reentry not in ("reset", "carried") or type(split) is not bool):
        raise ValueError("partial translation, positive stiffness and explicit reentry required")
    cap = .2
    delta = cap/kt_Pa_m
    threshold = delta if reentry == "reset" else 2*delta
    s = shift_m
    outward = cap*(max(0., s-delta)**2/2+(1-s)*max(0., s-delta))
    back = cap*(max(0., s-threshold)**2/2+(1-s)*max(0., s-2*delta))
    # Contact evolves identically for all z. Exact material cuts leave
    # piecewise linear work densities, independent of triangle diagonals.
    y = [0., 1.]
    if split:
        y = sorted({0., s, 1., *[v for v in (delta, threshold) if v < s]})
    yz = np.array([[u, v] for u in y for v in (0., 1.)])
    faces = []
    for j in range(0, len(yz)-2, 2):
        faces.extend([[j, j+2, j+3], [j, j+3, j+1]])
    shoe = np.column_stack([np.ones(len(yz)), yz])
    rows = [dict(yz_m=yz.tolist(), local_faces=faces, mu=.2,
                 force_N=[0., 0., 0.], partner=dict(
                     shoe_xyz_m=shoe, platen_xyz_m=shoe+[-1., q, 0.],
                     kn_Pa_m=1., kt_Pa_m=kt_Pa_m,
                     clipped=dict(reference_m2=1.),
                     resident=dict(reentry=reentry, level=level, steps=1))) for q in (0., s, 0.)]
    losses = [sources(rows[:i]) for i in (2, 3)]
    work = [r["work_J"] for r in losses]
    return dict(reentry=reentry, level=level, shift_m=s, kt_Pa_m=kt_Pa_m, split=split,
                samples=[r["samples"] for r in losses], work_J=work,
                reference_J=[outward, back], error_J=np.subtract(work, [outward, back]).tolist(),
                unresolved_cap_N=[r["unresolved_cap_N"] for r in losses])


if __name__ == "__main__":
    for mode in ("reset", "carried"):
        for split in (False, True):
            print(json.dumps(study(mode, split=split), allow_nan=False), flush=True)
