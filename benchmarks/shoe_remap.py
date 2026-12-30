"""Preserve distinct Coulomb states on a changed triangulation in material coordinates."""
import json

import numpy as np

from os_physics import overlap
from .shoe_stroke_history import history


def transfer(old_m, new_m, state, kt_Pa_m=1e12, tolerance=1e-10):
    """Counterclockwise triangles in a shared tangential frame, one state per old cell."""
    def mesh(data):
        triangles = np.asarray(data, float)
        if (triangles.shape != (len(triangles), 3, 2) or not len(triangles)
                or not np.isfinite(triangles).all()):
            raise ValueError("expected finite planar triangles")
        ids = np.arange(3*len(triangles)).reshape(-1, 3)
        return overlap._surface(triangles.reshape(-1, 2), ids, 1)

    old, _, a = mesh(old_m)
    new, _, b = mesh(new_m)
    if not 0 < kt_Pa_m < np.inf or not 0 <= tolerance < 1:
        raise ValueError("invalid contact stiffness or relative coverage tolerance")
    fields = {k: np.asarray(state[k], float) for k in ("shear_Pa", "slip_m", "dissipated_J_m2")}
    if any(v.shape != a.shape or not np.isfinite(v).all()
           or (k != "shear_Pa" and v.min() < 0) for k, v in fields.items()):
        raise ValueError("expected a valid state per old cell")
    source, target, cells, areas = [], [], [], []
    for i, j in overlap._pairs(old, new):
        for area, tri in overlap._clip(old[i], new[j]):
            source.append(i)
            target.append(j)
            cells.append(tri.tolist())
            areas.append(area)
    ca = np.bincount(source, weights=areas, minlength=len(a))
    cb = np.bincount(target, weights=areas, minlength=len(b))
    left = overlap._coverage(a, ca, tolerance)
    right = overlap._coverage(b, cb, tolerance)

    def totals(weights):
        return dict(reaction_N=float(-weights@fields["shear_Pa"]),
                    stored_J=float(weights@fields["shear_Pa"]**2/(2*kt_Pa_m)),
                    dissipated_J=float(weights@fields["dissipated_J_m2"]),
                    slip_m3=float(weights@fields["slip_m"]))

    row = dict(old=left, new=right, before=totals(a), retained=totals(ca),
               source=source, target=target, areas_m2=areas, triangles_m=cells,
               state={k: v[source].tolist() for k, v in fields.items()})
    if left["uncovered_faces"] or right["uncovered_faces"]:
        row["unresolved"] = "uncovered history or new material"
    return row


def compare():
    # Split a 1 cm square on opposite diagonals before reversing the drive.
    xy = .01*np.array([[0, 0], [1, 0], [1, 1], [0, 1]])
    old = xy[[[0, 1, 2], [0, 2, 3]]]
    new = xy[[[1, 2, 3], [1, 3, 0]]]
    p = np.array([[1e6, 4e6], [1e6, 4e6], [2e6, 2e6]])
    d = [0., 9e-7, -6e-7]
    options = dict(save=True, drive_N_m=1e8)
    first = history(p[:2], [5e-5]*2, d[:2], [0., 1.], **options)
    row = transfer(old, new, first["final"])
    if "unresolved" not in row:
        row["restart"] = history(p[1:, row["source"]], row["areas_m2"], d[1:], [1., 2.],
                                 initial=row["state"], **options)
        row["direct"] = history(p, [5e-5]*2, d, [0., 1., 2.], **options)
    return row


if __name__ == "__main__":
    print(json.dumps(compare(), allow_nan=False))
