"""Temperature influence on the signed slope of a pulsed pad with a bead."""
import argparse
from itertools import combinations
import json

import numpy as np

from os_physics import solid
from os_physics.project import run
from .panel_bead import request


def virtual_load(case, axis=1):
    """P2 force dual to area least-squares slope of u_x versus y or z on x=L."""
    if axis not in (1, 2):
        raise ValueError("choose tangential coordinate 1 or 2")
    model = case["structure"]
    x = np.asarray(model["nodes_m"])
    face = case["additional_sources"]["joint"]["integrated_surface"]["faces"]
    force = np.zeros_like(x)
    mids = {}
    for tri in face:
        a, b, c = x[tri]
        area = np.linalg.norm(np.cross(b-a, c-a))/2
        q = 12*(x[tri, axis]-.005)/.01**4
        force[tri, 0] += area*(3*q-q.sum())/60
        for i, j in combinations(range(3), 2):
            pair = tuple(sorted((tri[i], tri[j])))
            mids[pair] = mids.get(pair, 0.)+area*(q.sum()+q[i]+q[j])/15
    return dict(model, loads_N=force.tolist(),
                midpoint_loads_N=[[list(edge), [float(v), 0., 0.]] for edge, v in mids.items()])


def divergence(model):
    """Adjoint divergence at element corners and scaled volume."""
    field = solid.solve(**model)
    x = np.asarray(model["nodes_m"])
    ids = np.asarray(model["tetrahedra"])
    u = np.asarray(field["displacement_m"])[ids]
    edges = {tuple(sorted(pair)): v for pair, v in
             zip(field["mid_edges"], field["mid_displacement_m"], strict=True)}
    J = x[ids[:, 1:]]-x[ids[:, :1]]
    volume = abs(np.linalg.det(J))/6
    grad = np.linalg.inv(J).transpose(0, 2, 1)
    grad = np.concatenate((-grad.sum(axis=1, keepdims=True), grad), axis=1)
    # P2 divergence is linear on each tetrahedron. Evaluate at all corners.
    diag = np.sum(grad*u, axis=2)
    div = 4*diag-diag.sum(axis=1, keepdims=True)
    for i, j in combinations(range(4), 2):
        v = np.array([edges[tuple(sorted((row[i], row[j])))] for row in ids])
        div[:, i] += 4*np.sum(grad[:, j]*v, axis=1)
        div[:, j] += 4*np.sum(grad[:, i]*v, axis=1)
    mat, = model["materials"]
    scale = mat["E_Pa"]*mat["alpha_per_K"]/(1-2*mat["nu"])
    return ids, div, scale*volume


def influence(model):
    """Integrate adjoint volumetric strain against each linear temperature basis."""
    ids, div, scaled = divergence(model)
    weight = np.zeros(len(model["nodes_m"]))
    np.add.at(weight, ids, scaled[:, None]*(div+div.sum(axis=1, keepdims=True))/20)
    return weight


def direct(model, rise, axis=1):
    """Independent structural solve on the difference, cancelling static loads."""
    if axis not in (1, 2):
        raise ValueError("choose tangential coordinate 1 or 2")
    state = solid.solve(**dict(model, loads_N=None, midpoint_loads_N=[]), delta_K=rise)
    x = np.asarray(model["nodes_m"])
    # Degree-three exact triangle rule, independent of virtual force assembly.
    z = np.asarray(state["displacement_m"])[:, 0]
    edge = {tuple(sorted(pair)): v[0] for pair, v in
            zip(state["mid_edges"], state["mid_displacement_m"], strict=True)}
    ans = 0.
    for cell in model["tetrahedra"]:
        tri = [i for i in cell if x[i, 0] == .01]
        if len(tri) != 3:
            continue
        a, b, c = x[tri]
        area = np.linalg.norm(np.cross(b-a, c-a))/2
        for w, l in zip([-27/48, 25/48, 25/48, 25/48],
                        np.vstack((np.ones(3)/3, .2+.4*np.eye(3))), strict=True):
            ux = (l*(2*l-1)) @ z[tri]
            for i, j in combinations(range(3), 2):
                ux += 4*l[i]*l[j]*edge[tuple(sorted((tri[i], tri[j])))]
            ans += w*area*ux*(l @ x[tri, axis]-.005)
    return 12*ans/.01**4


def compare(n, shield, check=False):
    data = run(request(n, 10000., 0., shield), "import_loads")
    model = virtual_load(data["case"])
    weight = influence(model)
    result = dict(n=n, shield=shield)
    for cap, after in data["loaded"].items():
        before = data["continuous"][cap]
        out = {}
        for name in ("history_K", "interval_mean_K"):
            a, b = np.array(before[name])-300, np.array(after[name])[:, :-1]-300
            out[name] = dict(bare_rad=(a @ weight).tolist(), loaded_rad=(b @ weight).tolist(),
                             difference_rad=((b-a) @ weight).tolist())
            if check:
                out[name]["direct_difference_rad"] = [float(direct(model, d)) for d in b-a]
        result[cap] = out
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--divisions", type=int, nargs="+", default=[4, 8])
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    for n in args.divisions:
        for shield in (False, True):
            print(json.dumps(compare(n, shield, args.check), allow_nan=False), flush=True)
