"""Six-panel signed heat and unequal biaxial stresses across shared edges."""
import argparse
import json

import numpy as np

from benchmarks.remesh_bending import ALPHA, E, L, NU, block
from os_physics import solve
from os_physics.gmsh import transfer_panels

G = np.array([1000., -500., 250.])
STRESS = np.array([2.e6, -1.e6, 0.])


def case(n=2, order=2):
    if order not in (1, 2):
        raise ValueError("order must be 1 or 2")
    source, target = block(3, 3), block(n, n)
    count = len(source["nodes_m"])
    panels = {}
    for axis, label in enumerate("xyz"):
        for sign, suffix in ((1, "+"), (-1, "-")):
            normal = sign*np.eye(3)[axis]
            panels[label+suffix] = dict(flux_W_m2=np.full(count, 10*(G @ normal)),
                                        traction_Pa=np.tile(STRESS*normal, (count, 1)))
    data = transfer_panels(source, target, panels, quadratic=order == 2)
    s = {k: target[k] for k in ("nodes_m", "tetrahedra", "frame")}
    s.update(materials=[dict(E_Pa=E, nu=NU, alpha_per_K=ALPHA)],
             material_ids=[0]*len(s["tetrahedra"]), **data["structure_loads"],
             fixed=[0, 1, 2, 3*n+1, 3*n+2, 3*n*(n+1)+2])
    return dict(kind="assembly", structure=s, triangles=[], absorption=None, reference_K=300,
                fixed_K={"0": 300}, additional_sources=data["additional_sources"],
                metadata=dict(coverage=data["coverage"], source="synthetic folded load"),
                conductivity_W_mK=[10], observe=target["node_sets"]["x+"])


def compare(n, order):
    model = case(n, order)
    result = solve(model)
    s = result["structure"]
    x = np.asarray(model["structure"]["nodes_m"])
    temp_error = result["temperature_K"] - (300+x @ G)
    u = np.asarray(s["displacement_m"])
    if order == 2:
        x = np.vstack((x, x[s["mid_edges"]].mean(axis=1)))
        u = np.vstack((u, s["mid_displacement_m"]))
    # Set v,w at the x tip and w at the y tip to zero by a rigid rotation.
    spin = L/2*np.array([G[2], -G[2], G[1]])
    thermal = x*(x @ G)[:, None] - np.outer((x*x).sum(axis=1)/2, G)
    strain = ((1+NU)*STRESS-NU*STRESS.sum())/E
    exact = x*strain + ALPHA*(thermal+np.cross(spin, x))
    return dict(n=n, order=order, balance_W=result["balance_W"],
                temperature_error_K=float(max(abs(temp_error))),
                displacement_error_m=float(max(np.linalg.norm(u-exact, axis=1))),
                stress_error_Pa=float(np.max(abs(s["stress_Pa"]-np.r_[STRESS, 0., 0., 0.]))))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", type=int, nargs=2, metavar=("N", "ORDER"))
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(case(*args.emit), allow_nan=False))
    else:
        for n in (2, 4):
            for order in (1, 2):
                print(json.dumps(compare(n, order), allow_nan=False))
