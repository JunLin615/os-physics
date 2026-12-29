"""Manufactured gradient and pure bending across nonmatching load triangles."""
import argparse
import json

import numpy as np

from os_physics import mesh, solve
from os_physics.gmsh import compare_patch

L, E, NU, ALPHA, GRAD, KAPPA = .01, 7e10, .22, 8e-6, 1000., .01


def block(n, layers):
    b = mesh.solve([n, n, layers], [L]*3, "bench")
    b["node_tags"] = list(range(len(b["nodes_m"])))
    return b


def exact(points):
    x, y, z = points.T
    thermal = ALPHA*GRAD*np.column_stack(((x*x-y*y-z*z)/2, x*y, x*z))
    # Infinitesimal rotation KAPPA*L/2 about z fixes v(L,0,0).
    bend = KAPPA*np.column_stack((x*(y-L/2)-L*y/2,
                                  (L*x-x*x-NU*(y*y-L*y-z*z))/2, -NU*(y-L/2)*z))
    return thermal+bend


def case(plane, layers, order):
    if plane < 2 or order not in (1, 2):
        raise ValueError("use at least two in-plane intervals and order 1 or 2")
    src, b = block(3, 3), block(plane, layers)
    y = np.asarray(src["nodes_m"])[:, 1]
    force = np.zeros_like(b["nodes_m"], dtype=float)
    power = np.zeros(len(force))
    mids = []
    for side, sign in (("x-", -1), ("x+", 1)):
        traction = np.outer(y-L/2, [sign*E*KAPPA, 0, 0])
        transfer = compare_patch(src, b, side, traction_Pa=traction, quadratic=order == 2,
                                 flux_W_m2=np.full(len(y), 10*GRAD) if sign > 0 else None)
        if not transfer["within"]:
            raise ValueError("incomplete transfer")
        ids = transfer["rebuilt_node_tags"]
        if order == 2:
            force[ids] += transfer["rebuilt_quadratic_loads_N"]
            mids.extend(transfer["rebuilt_midpoint_loads_N"])
        else:
            force[ids] += transfer["rebuilt_loads_N"]
        if sign > 0:
            power[ids] = transfer["rebuilt_power_W"]
    s = {k: b[k] for k in ("nodes_m", "tetrahedra", "frame")}
    s.update(materials=[dict(E_Pa=E, nu=NU, alpha_per_K=ALPHA)],
             material_ids=[0]*len(s["tetrahedra"]), order=order,
             fixed=[0, 1, 2, 3*plane+1, 3*plane+2, 3*plane*(plane+1)+2],
             loads_N=force.tolist(), midpoint_loads_N=mids)
    heat = dict(source="synthetic gradient", faces=b["faces"]["x+"], nodal_power_W=power.tolist())
    return dict(kind="assembly", structure=s, triangles=[], absorption=None, reference_K=300,
                fixed_K={str(i): 300 for i in b["node_sets"]["x-"]},
                additional_sources=dict(end=dict(integrated_surface=heat)),
                conductivity_W_mK=[10], observe=b["node_sets"]["x+"])


def compare(plane, layers, order):
    model = case(plane, layers, order)
    result = solve(model)
    fields = result["structure"]
    x = np.array(model["structure"]["nodes_m"])
    centers = x[model["structure"]["tetrahedra"]].mean(axis=1)
    stress = np.array(fields["stress_Pa"])
    stress[:, 0] -= E*KAPPA*(centers[:, 1]-L/2)
    u = np.array(fields["displacement_m"])
    coords = x
    if order == 2:
        coords = np.vstack((x, x[fields["mid_edges"]].mean(axis=1)))
        u = np.vstack((u, fields["mid_displacement_m"]))
    return dict(plane=plane, layers=layers, order=order,
                heat_out_W=sum(result["sink_W"]),
                max_temperature_error_K=float(max(abs(result["temperature_K"]-(300+GRAD*x[:, 0])))),
                max_displacement_error_m=float(max(np.linalg.norm(u-exact(coords), axis=1))),
                centroid_stress_rms_Pa=float(np.sqrt(np.mean((stress**2) @ [1, 1, 1, 2, 2, 2]))))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", type=int, nargs=3, metavar=("PLANE", "LAYERS", "ORDER"))
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(case(*args.emit), allow_nan=False))
    else:
        for n in (2, 4):
            for layers in (1, 2):
                for order in (1, 2):
                    print(json.dumps(compare(n, layers, order), allow_nan=False))
