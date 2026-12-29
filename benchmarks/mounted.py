"""Compare synthetic underside pad locations through a cold/hot/cold sequence."""
import argparse
import json

import numpy as np

from os_physics import solve


def build(n, pad, watts, increments=1, *, layers=None, extra_x_m=()):
    if increments < 1 or n < 1 or pad not in ("inner", "outer") or watts < 0:
        raise ValueError("positive subdivision and increments, inner/outer pad and nonnegative watts required")
    layers = n if layers is None else layers
    added = np.asarray(extra_x_m, float)
    if added.ndim != 1 or not np.all((added > 0) & (added < .04)):
        raise ValueError("extra x coordinates must lie inside the plate")
    axis = np.unique(np.r_[np.linspace(0., .04, 4*n+1), added])
    if np.min(np.diff(axis)) < 1e-12:
        raise ValueError("nearly coincident x coordinates")
    mesh = solve(dict(kind="mesh", shape=[len(axis)-1, 2*n, layers], size_m=[.04,.02,.005], frame="bench"))
    x = np.asarray(mesh["nodes_m"])
    if len(added):
        x[:, 0] = np.tile(axis, (2*n+1)*(layers+1))
        mesh["nodes_m"] = x.tolist()
    base = mesh["node_sets"]["x-"]
    start = .01 if pad == "inner" else .03
    faces = [f for f in mesh["faces"]["z-"] if start < x[f, 0].mean() < start+.01]
    # Area-weighted degree-two rule for linear irradiance times basis.
    rule = np.eye(3)*.5 + 1/6
    triangles = x[mesh["faces"]["z+"]]
    points = (rule @ triangles).reshape(-1,3)
    weights = points[:,0]
    if len(added):
        a, b, c = triangles.transpose(1,0,2)
        weights = weights * np.repeat(np.linalg.norm(np.cross(b-a, c-a), axis=1), 3)
    projection = solve(dict(kind="transfer", operation="power", frame="bench", mesh_frame="bench",
                            source="synthetic linear heating", nodes_m=x.tolist(), points_m=points.tolist(),
                            triangles=mesh["faces"]["z+"], power_W=(watts*weights/weights.sum()).tolist(),
                            total_W=watts))
    if projection["uncovered_indices"] or abs(projection["balance_error_W"]) > 1e-11:
        raise ValueError("incomplete heating footprint")
    cells = mesh["tetrahedra"]
    load = np.asarray(projection["nodal_power_W"])
    ramp = [dict(extra_power_W=(load*i/increments).tolist()) for i in range(increments+1)]
    return dict(kind="surface_contact", metadata=dict(source="synthetic pad study", pad=pad, n=n,
                                                       increments=increments, watts=watts),
                structure=dict(frame="bench", nodes_m=x.tolist(), tetrahedra=cells,
                               material_ids=[0]*len(cells), fixed=[3*i+j for i in base for j in range(3)],
                               materials=[dict(E_Pa=70e9, nu=.22, alpha_per_K=8e-6)]),
                patches=[dict(faces=faces, kn_Pa_m=1e11, kt_Pa_m=5e10, mu=.25,
                              preload_Pa=5e4, bath_K=300, slope_W_KN=.02)],
                thermal=dict(reference_K=300, fixed_K={str(i):300 for i in base},
                             nodal_power_W=[0.]*len(x), conductivity_W_mK=[8.]),
                steps=ramp + ramp[-2::-1])


def compare(case):
    result = solve(case)
    x = np.array(case["structure"]["nodes_m"])
    grid_error = np.abs(x[:,:2] - .01*np.rint(x[:,:2]/.01))
    ids = np.flatnonzero((x[:,2] == .005) & (grid_error.max(axis=1) < 1e-12))
    cold, hot, cooled = result["history"][::case["metadata"]["increments"]]
    def points(step):
        return np.asarray(step["structure"]["deformed_m"])[ids]
    baseline = points(cold)
    rows = []
    for step in (hot, cooled):
        pose = solve(dict(kind="transfer", operation="pose", source="synthetic pad study",
                          frame="bench", points_m=baseline.tolist(),
                          displacement_m=(points(step)-baseline).tolist(), normals=[[0,0,1]]*len(ids)))
        normal = np.array(pose["rotation"])[:,2]
        rows.append(dict(tilt_y_rad=float(np.arctan2(normal[0], normal[2])),
                         residual_pv_m=pose["sag_pv_m"], peak_K=max(step["temperature_K"]),
                         pad_W=sum(step["heat_out_W"]), balance_W=step["balance_W"],
                         sliding=step["state"].count("slip")))
    return dict(**case["metadata"], samples=len(ids), hot=rows[0], cooled=rows[1])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=2)
    parser.add_argument("--pad", choices=["inner","outer"], default="outer")
    parser.add_argument("--watts", type=float, default=.5)
    parser.add_argument("--increments", type=int, default=1)
    parser.add_argument("--emit", action="store_true", help="print solver input with all nodes")
    args = parser.parse_args()
    case = build(args.n, args.pad, args.watts, args.increments)
    print(json.dumps(case if args.emit else compare(case), allow_nan=False))
