"""One elastic gauge with independent condensed tangential stiffness."""
import argparse
import json

import numpy as np
from os_physics import solve

if __package__:
    from .friction_orbit import orbit, straight
else:
    from friction_orbit import orbit, straight


def elastic(count):
    original = orbit(count)
    # Rotate the stroke into the xy plane and double it for series compliance.
    steps = [dict(support_m=[[2*y, 2*z, 0.]])
             for step in original["steps"] for _, y, z in step["support_m"]]
    nodes = [[0., 0., 0.], [.01, 0., 0.], [0., .01, 0.], [-.01, 0., 0.],
             [0., -.01, 0.], [0., 0., .01]]
    faces = [[0, j+1, (j+1)%4+1] for j in range(4)]
    structure = dict(frame="bench", nodes_m=nodes, tetrahedra=[f+[5] for f in faces],
                     materials=[dict(E_Pa=5e7, nu=0.)], material_ids=[0]*4, fixed=list(range(2, 18)))
    patch = dict(faces=faces, kn_Pa_m=1e11, kt_Pa_m=1e10, mu=.3, preload_Pa=1e5)
    return dict(kind="surface_contact", structure=structure, patches=[patch], steps=steps,
                metadata=dict(source="synthetic elastic orbit", intervals=count), tolerance_N=1e-11)


def compare(count):
    model = elastic(count)
    out = solve(model)
    steps = out["history"]
    points = np.array([s["support_m"][0][:2] for s in model["steps"]])
    spring = points[0]
    reference = [spring/2]
    exact_polygon = 0.
    for motion in np.diff(points, axis=0):
        spring, travel = straight(spring, motion, 6e-6)
        reference.append(spring/2)
        exact_polygon += 2*travel
    displacement = np.array([s["structure"]["displacement_m"][0][:2] for s in steps])
    center = np.all(np.array(out["sample_m"]) == 0., axis=1)
    work = sum(np.array(s["slip_work_J"])[center].sum() for s in steps)
    predicted = np.array([np.array(s["force_N"])[center, :2].sum(axis=0) for s in steps])/(2/3*1e6)
    return dict(intervals=count, center_work_J=float(work), exact_circle_J=float(32e-6*np.pi),
                polygon_J=float(exact_polygon),
                max_update_error_m=float(np.linalg.norm(displacement-reference, axis=1).max()),
                stiffness_residual_m=float(abs(predicted-displacement).max()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", type=int)
    args = parser.parse_args()
    if args.emit is not None:
        print(json.dumps(elastic(args.emit)))
    else:
        for n in (8, 16, 32, 64):
            print(json.dumps(compare(n)))
