"""Locally bisect two observed fronts and check their independent spring solution."""
import argparse
import json

import numpy as np

from os_physics import solve


L, W, H = .01, .004, .002
ANGLE, EDGE, SLIDE = .001, .0037, .9e-6
KN, KT, MU = 1.e11, 1.e11, .31


def case(axis):
    """Keep the pivot on the upper face to isolate monotone y sliding."""
    grid = solve(dict(kind="mesh", shape=[len(axis)-1, 1, 1],
                      size_m=[L, W, H], frame="bench"))
    nodes = np.array(grid["nodes_m"])
    nodes[:, 0] = np.tile(axis, 4)
    body = dict(frame="bench", nodes_m=nodes.tolist(), tetrahedra=grid["tetrahedra"],
                material_ids=[0]*len(grid["tetrahedra"]), materials=[dict(E_Pa=1.e9, nu=.2)],
                fixed=list(range(3*len(nodes))))
    patch = dict(faces=grid["faces"]["z+"], kn_Pa_m=KN, kt_Pa_m=KT,
                 mu=MU, gap_m=EDGE*ANGLE)
    steps = [dict(rotation_rad=[[0., ANGLE, 0.]], support_m=[[-ANGLE*H, y, 0.]])
             for y in (0., SLIDE)]
    return dict(kind="surface_contact", structure=body, patches=[patch], steps=steps)


def exact():
    """Integrate piecewise tractions and shear times irreversible travel."""
    active = L-EDGE
    span = KT*SLIDE/(MU*KN*ANGLE)
    return dict(front_m=[EDGE, EDGE+span], normal_N=W*KN*ANGLE*active**2/2,
                shear_N=W*KT*SLIDE*(active-span/2),
                slip_work_J=W*KT*SLIDE**2*span/6)


def assess(axis):
    result = solve(case(axis))
    start, end = result["history"]
    states = {}
    for (x, _, _), state in zip(result["sample_m"], end["state"]):
        if states.setdefault(x, state) != state:
            raise ArithmeticError("state varies across strip width")
    pairs = [(a, b) for a, b in zip(axis, axis[1:]) if states[a] != states[b]]
    if [(states[a], states[b]) for a, b in pairs] != [("open", "slip"), ("slip", "stick")]:
        raise ArithmeticError("unresolved slip band, refine the seed grid")
    mid = np.mean(pairs, axis=1)
    reference = exact()
    force = end["resultants"][0]["force_N"]
    travel = np.subtract(end["anchor_m"], start["anchor_m"])
    work = -np.sum(travel*np.array(end["force_N"]))
    return dict(cells=len(axis)-1, brackets_m=np.array(pairs).tolist(),
                midpoint_error_m=(mid-reference["front_m"]).tolist(),
                normal_error_N=-force[2]-reference["normal_N"],
                shear_error_N=force[1]-reference["shear_N"],
                slip_work_error_J=float(work)-reference["slip_work_J"])


def study(levels=5, *, interior=False):
    axis = np.linspace(0., L, 5)
    for level in range(levels+1):
        local = assess(axis)
        yield dict(level=level, local=local, uniform=assess(np.linspace(0., L, len(axis))))
        marks = np.mean(local["brackets_m"], axis=1)
        if interior:
            left, right = local["brackets_m"]
            slipping = axis[(axis >= left[1]) & (axis <= right[0])]
            marks = np.r_[marks, (slipping[:-1]+slipping[1:])/2]
        axis = np.sort(np.r_[axis, marks])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", action="store_true", help="emit initial JSON for os-physics")
    if parser.parse_args().case:
        print(json.dumps(case(np.linspace(0., L, 5))))
    else:
        print(json.dumps(exact()))
        for interior in (False, True):
            for row in study(interior=interior):
                print(json.dumps(dict(row, interior=interior)))
