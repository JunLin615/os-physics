"""Resolve weak balance, face jumps and peak volumes on different P2 grids."""
import json

import numpy as np

from os_physics import mesh, solve
from .layer_balance import assemble, jumps
from .layer_crossing import crossing_case


def face_report(grid, stress):
    """Integrate squared affine traction jumps and sample all incident traces."""
    x = np.array(grid["nodes_m"])
    rows = jumps(grid, stress)
    mass = (np.eye(3)+1)/12
    square = np.zeros(3)
    peak = np.zeros(3)
    area = 0.
    probes = {"corner": [0., 0.], "center": [.005, .005]}
    samples = {name: [] for name in probes}
    for row in rows:
        a, b, c = x[row["face"]]
        weight = np.linalg.norm(np.cross(b-a, c-a))/2
        area += weight
        delta = np.array(row["left_minus_right_Pa"])
        square += weight*np.diag(delta.T @ mass @ delta)
        peak = np.maximum(peak, abs(delta).max(axis=0))
        basis = np.column_stack([x[row["face"], 1:], np.ones(3)])
        for key, yz in probes.items():
            bary = np.linalg.solve(basis.T, [*yz, 1.])
            if min(bary) >= -1e-14:
                samples[key].append((bary @ delta).tolist())
    return dict(area_m2=float(area), max_Pa=peak.tolist(), rms_Pa=np.sqrt(square/area).tolist(),
                jumps_Pa=samples)


def model_for(axial, transverse, heated, *, clamp_splits=None, corner=False, interface_um=0):
    if (axial, transverse) not in ((2, 1), (4, 1), (2, 2), (4, 2), (6, 2), (2, 4), (2, 8), (6, 8)):
        raise ValueError("use a registered rod grid")
    model, _ = crossing_case(3, heated)
    model["target"]["shape"] = [axial, transverse, transverse]
    if clamp_splits is not None:
        if type(clamp_splits) is not int or clamp_splits not in (0, 1, 2, 3):
            raise ValueError("use up to three axial clamp splits")
        points = np.linspace(0., 1., axial+1)
        for _ in range(clamp_splits):
            points = np.insert(points, 1, points[1]/2)
        model["target"]["axis_fractions"] = {"x": points.tolist()}
        model["target"]["shape"][0] += clamp_splits
    if corner:
        if transverse != 8:
            raise ValueError("corner refinement requires eight transverse cells")
        axes = model["target"].setdefault("axis_fractions", {})
        axes["y"] = sorted([i/8 for i in range(9)]+[1/16, 3/16])
        axes["z"] = [1-u for u in reversed(axes["y"])]
        model["target"]["shape"][1:] = [10, 10]
    if type(interface_um) is not int or abs(interface_um) > 10:
        raise ValueError("integer interface offset within +/-10 um required")
    if interface_um:
        axes = model["target"].setdefault("axis_fractions", {})
        line = axes.setdefault("x", np.linspace(0., 1., axial+1).tolist())
        line[line.index(.5)] += interface_um/20000
    interface = .02*(.5+interface_um/20000)
    grid = mesh.solve(**model["target"])
    x = np.array(grid["nodes_m"])
    material_ids = (x[grid["tetrahedra"], 0].mean(axis=1) > interface).astype(int).tolist()
    options = model["mechanics"]
    options.update(material_ids=material_ids,
                   fixed=[3*i+j for i in grid["node_sets"]["x-"] for j in range(3)],
                   tractions=[[face, [7e6, 0., 0.]] for face in grid["faces"]["x+"]])
    # Original cell numbers change with mesh. Regenerate every incident side.
    model["stress_points"] = {f"{i}-{j}": dict(cell=i, point_m=x[k].tolist())
                              for i, cell in enumerate(grid["tetrahedra"])
                              for j, k in enumerate(cell) if x[k, 0] == interface}
    return model, grid


def study(axial, transverse, heated):
    model, grid = model_for(axial, transverse, heated)
    nodes, _, K, f, u, stress = assemble(grid, model["mechanics"], model["rise_K"][:4])
    residual = (K @ u-f).reshape(2, -1, 3)
    joint = residual[:, nodes[:, 0] == .01]
    solid = solve(model)["mechanics"]
    delta = [stress[k]-row["stress_Pa"] for k, row in solid["stress_points"].items()]
    band = solid["stress_extrema"]["global_bands"]["von_mises_max"]
    return dict(shape=model["target"]["shape"], heated=heated,
                interface_N=joint.sum(axis=1).tolist(), imbalance_N=float(abs(joint.sum(axis=0)).max()),
                stress_error_Pa=np.max(np.abs(delta), axis=0).tolist(),
                peak_Pa=band["peak_score_Pa"], volume_m3=band["volume_inner_outer_m3"],
                **face_report(grid, stress))


if __name__ == "__main__":
    for grid in ((2, 1), (4, 1), (2, 2), (4, 2), (6, 2)):
        for state in (False, True):
            print(json.dumps(study(*grid, state), allow_nan=False), flush=True)
