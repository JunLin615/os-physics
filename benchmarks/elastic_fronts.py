"""Compare contact-state refinement and fixed-gauge readout on a compliant strip."""
import argparse
import json
import numpy as np
from os_physics import solve


def case(axis, ny=2, nz=2, increments=1):
    """A two-end mount with a free underside between its clamps."""
    grid = solve(dict(kind="mesh", shape=[len(axis)-1, ny, nz], frame="bench",
                      size_m=[.01, .004, .002]))
    nodes = np.array(grid["nodes_m"])
    nodes[:, 0] = np.tile(axis, (ny+1)*(nz+1))
    fixed = grid["node_sets"]["x-"] + grid["node_sets"]["x+"]
    body = dict(frame="bench", nodes_m=nodes.tolist(), tetrahedra=grid["tetrahedra"],
                material_ids=[0]*len(grid["tetrahedra"]), materials=[dict(E_Pa=5.e9, nu=.25)],
                fixed=[3*i+j for i in fixed for j in range(3)])
    patch = dict(faces=grid["faces"]["z+"], kn_Pa_m=1.e11, kt_Pa_m=1.e11,
                 mu=.31, gap_m=3.7e-6)
    steps = [dict(rotation_rad=[[0., .001, 0.]], support_m=[[-2.e-6, y, 0.]])
             for y in np.linspace(0., .9e-6, increments+1)]
    return dict(kind="surface_contact", structure=body, patches=[patch], steps=steps)


def assess(axis, **options):
    model = case(axis, **options)
    result = solve(model)
    end = result["history"][-1]
    rows = {}
    for (x, y, _), state in zip(result["sample_m"], end["state"]):
        rows.setdefault(y, {})[x] = state
    marked = set()
    transitions = []
    for y, row in sorted(rows.items()):
        for a, b in zip(axis, axis[1:]):
            if row[a] != row[b]:
                transitions.append([y, a, b, row[a], row[b]])
                marked.add((a+b)/2)
    fields = end["structure"]
    nodes = np.array(model["structure"]["nodes_m"])
    displacement = np.array(fields["displacement_m"])
    def gauge(x):
        index, = np.flatnonzero(np.all(np.isclose(nodes, [x,.002,0], atol=1e-13, rtol=0), axis=1))
        return displacement[index, 2]
    tilt = (gauge(.0025)-gauge(.0075))/.005
    return dict(nx=len(axis)-1, dofs=fields["dofs"], stiffness_nnz=fields["stiffness_nnz"],
                newton_lu_count=sum(sum(h["iterations"]) for h in result["history"]),
                force_N=end["resultants"][0]["force_N"], tilt_y_rad=float(tilt),
                transitions_m=transitions), sorted(marked)


def study():
    axis = np.linspace(0., .01, 9)
    for level in range(4):
        row, marks = assess(axis)
        yield dict(row, local_level=level)
        axis = np.sort(np.r_[axis, marks])
    for n in (16, 32, 64):
        yield assess(np.linspace(0., .01, n+1))[0]
    for ny, nz in ((4, 2), (2, 4), (4, 4)):
        yield dict(assess(np.linspace(0., .01, 33), ny=ny, nz=nz)[0], ny=ny, nz=nz)
    yield dict(assess(np.linspace(0., .01, 33), increments=8)[0], increments=8)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", action="store_true")
    if parser.parse_args().case:
        print(json.dumps(case(np.linspace(0., .01, 9))))
    else:
        for row in study():
            print(json.dumps(row), flush=True)
