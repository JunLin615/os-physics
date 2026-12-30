"""Independent tangential strokes on frozen positive-heater pressure snapshots."""
import argparse
import json

import numpy as np

from os_physics import solid
from .shoe_branches import model
from .shoe_heater_capacity import compare as prepare
from .shoe_tree import FAILURES


def _cut(vertices, level, sign):
    """Clip a triangle or its convex remainder in (y,z,signed pressure)."""
    kept = []
    for a, b in zip(vertices, vertices[1:]+vertices[:1]):
        x, y = sign*(a[2]-level), sign*(b[2]-level)
        if x >= 0:
            kept.append(a)
        if x*y < 0:
            kept.append(a+(b-a)*(x/(x-y)))
    return kept


def _moments(vertices):
    # Area and first two pressure integrals over a fan.
    total = np.zeros(3)
    for b, c in zip(vertices[1:], vertices[2:]):
        a = vertices[0]
        area = abs((b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]))/2
        p = np.array([a[2], b[2], c[2]])
        total += area*np.array([1., p.mean(), (p.sum()**2+p@p)/12])
    return total


def stroke(triangles, *, travel_m=3e-7, kt_Pa_m=1e12, mu=.2, levels=(0, 2, 4)):
    """Uniform ramp from zero shear at fixed signed P1 pressure, fixed pairing."""
    tri = np.asarray(triangles, float)
    if (tri.ndim != 3 or tri.shape[1:] != (3, 3) or not len(tri)
            or not np.all(np.isfinite(tri))):
        raise ValueError("expected triangles of (y_m, z_m, signed_Pa)")
    if not all(0 < v < np.inf for v in (travel_m, kt_Pa_m, mu)):
        raise ValueError("positive finite travel, stiffness and friction required")
    if any(type(k) is not int or k < 0 for k in levels):
        raise ValueError("nonnegative integer refinement levels required")
    limit = kt_Pa_m*travel_m/mu
    contact, sliding = np.zeros(3), np.zeros(3)
    for face in tri:
        if face[:, 2].max() <= 0:
            continue
        active = _cut(list(face), 0., 1)
        contact += _moments(active)
        if face[:, 2].min() < limit:
            sliding += _moments(_cut(active, limit, -1))

    def result(contact, sliding):
        area, force, _ = contact
        slip, first, second = sliding
        return dict(contact_m2=float(area), compression_N=float(force), sliding_m2=float(slip),
                    mean_sliding_m2=float(slip-first/limit),
                    dissipated_J=float(mu*travel_m*(first-second/limit)),
                    stored_J=float(.5*(mu**2/kt_Pa_m*second+kt_Pa_m*travel_m**2*(area-slip))))

    # Independent centroid rules. Process one original face at a time.
    levels = sorted(set(levels))
    samples = {k: np.zeros((2, 3)) for k in levels}
    for face in tri:
        a, b, c = face[:, :2]
        area = abs(np.linalg.det([b-a, c-a]))/2
        if area == 0:
            raise ValueError("degenerate face")
        values = face[None, :, 2]
        for k in range(max(levels, default=-1)+1):
            if k in samples:
                p = values.mean(axis=1)
                for i, mask in enumerate((p > 0, (p > 0) & (p < limit))):
                    q = p[mask]
                    samples[k][i] += area/len(p)*np.array([len(q), q.sum(), q@q])
            if k < levels[-1]:
                x, y, z = values.T
                u, v, w = (x+y)/2, (y+z)/2, (z+x)/2
                values = np.hstack(((x, u, w), (u, y, v), (w, v, z), (u, v, w))).T
    return dict(yield_Pa=limit, clipped=result(contact, sliding),
                centroids=[dict(level=k, **result(*samples[k])) for k in levels])


def compare(divisions=2, levels=(0, 2, 4), travel_m=3e-7, **settings):
    structure = model(1, 0., divisions=divisions)["structure"]
    stop, = structure["stops"]
    yz = np.asarray(structure["nodes_m"])[:, 1:]
    rows = prepare(divisions, **settings)
    for row in rows:
        if "runs" not in row:
            continue
        snapshots = [row["preparation"]]+[h for run in row["runs"] for h in run["holds"]]
        for h in snapshots:
            try:
                fields = solid.solve(**structure, delta_K=np.array(h["end_K"])-300)
                p = stop["stiffness_N_m3"]*(np.asarray(fields["displacement_m"])[:, 0]-stop["gap_m"])
                front = stroke(np.c_[yz, p][stop["faces"]], levels=levels, travel_m=travel_m)
                front["area_difference_m2"] = front["clipped"]["contact_m2"]-h["area_m2"]
                force = fields["stop_resultants"][0]["normal_force_N"]
                front["force_residual_N"] = front["clipped"]["compression_N"]+force
                h["stroke"] = front
            except FAILURES as exc:
                h["stroke_unresolved"] = str(exc)
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--divisions", type=int, default=2)
    p.add_argument("--levels", type=int, nargs="+", default=[0, 2, 4])
    p.add_argument("--travel-m", type=float, default=3e-7)
    p.add_argument("--fractions", type=float, nargs="+", default=[0., .5, 1.])
    p.add_argument("--capacities", type=float, nargs="+", default=[1e6])
    p.add_argument("--method", choices=["DOP853", "Radau"], default="DOP853")
    args = vars(p.parse_args())
    print(json.dumps(dict(settings=args, rows=compare(**args)), allow_nan=False))
