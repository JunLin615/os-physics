"""Compare spatially clipped samples to the last time span before equilibrium."""
import argparse
import json
from fractions import Fraction

import numpy as np

from os_physics.contact_partner import crossings
from os_physics.surface_contact import _interior
from .shoe_partner_feedback import _motion
from .shoe_partner_full import _samples


def exact_endpoint(point, weights, shoe, platen, faces):
    """Orientation in the saved binary geometry. Assumes positive winding."""
    def rational(x):
        return tuple(Fraction(float(v)) for v in x)

    def classify(q):
        def orientation(a, b):
            return (b[0]-a[0])*(q[1]-a[1])-(b[1]-a[1])*(q[0]-a[0])

        best = max(min(orientation(vertices[i], vertices[j])
                       for i, j in zip(f, (f[1], f[2], f[0]))) for f in faces)
        return "inside" if best > 0 else "outside" if best < 0 else "on_edge"

    vertices = [rational(v) for v in platen]
    w = rational(weights)
    # Normalize in exact arithmetic to enforce partition of unity
    # without choosing a privileged triangle vertex.
    rebuilt = [sum(a*b for a, b in zip(w, rational(column), strict=True))/sum(w)
               for column in np.asarray(shoe).T]
    return dict(stored=classify(rational(point)), normalized=classify(rebuilt))


def coverage(rows, level=0):
    """Screen final active points, including those the solver would reject."""
    if len(rows) < 2 or type(level) is not int or level < 0:
        raise ValueError("need one leg and nonnegative quadrature level")
    last = rows[-1]
    yz = np.asarray(last["yz_m"])
    faces = np.asarray(last["local_faces"])
    kn = last["partner"]["kn_Pa_m"]
    if any(not np.array_equal(r["local_faces"], faces) or not np.array_equal(r["yz_m"], yz)
           for r in rows):
        raise ValueError("keep the same material chart")
    shoe, platen = [np.array([r["partner"][key] for r in rows])
                    for key in ("shoe_xyz_m", "platen_xyz_m")]
    failed = []
    count = 0
    area = 0.
    for face, ids, N, M, w, p, _ in _samples(yz, faces, shoe, platen, kn, _interior(level)):
        count += 1
        area += w
        point = N @ shoe[-2:, face]
        span = crossings(platen[-2:], faces, point, 1.)[-1]
        if span["face"] is None:
            signs = exact_endpoint(point[-1, 1:], N, shoe[-1, face, 1:], platen[-1, :, 1:], faces)
            failed.append(dict(endpoint=signs, yz_m=(N @ yz[face]).tolist(), platen_face=ids.tolist(),
                               shape=M.tolist(), area_m2=float(w), cap_N=float(last["mu"]*w*p),
                               outside_fraction=1.-span["start_s"]))
    return dict(points=count, area_m2=float(area), off_chart=failed,
                outside_m2=sum(p["area_m2"] for p in failed),
                outside_cap_N=sum(p["cap_N"] for p in failed))


def cold(phases=(0., .5, 1.), level=0):
    # Build each zero-displacement chart independently, before the
    # temporal shear solver would stop on the first off-chart point.
    rows = [_motion([f], np.zeros((1, 8)), np.zeros((1, 4)), None, np.finfo(float).max,
                    "carried", 1e-5)[0] for f in phases]
    return coverage(rows, level)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--phases", type=float, nargs="+", default=[0., .5, 1.])
    parser.add_argument("--level", type=int, default=0)
    print(json.dumps(cold(**vars(parser.parse_args())), allow_nan=False))
