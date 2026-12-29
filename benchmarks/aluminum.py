"""NIST 6061-T6 curve-based reference for a synthetic 1D link."""
import argparse
import json
import math
from scipy.integrate import quad
from os_physics import solve

SOURCE = "https://trc.nist.gov/cryogenics/materials/6061%20Aluminum/6061_T6Aluminum_rev.htm"
K = (.07918, 1.0957, -.07277, .08084, .02803, -.09464, .04179, -.00571, 0)
CP = (46.6467, -314.292, 866.662, -1298.3, 1162.27, -637.795, 210.351, -38.3094, 2.96344)


def curve(t, coefficients):
    if not 4 <= t <= 300:
        raise ValueError("outside NIST data range")
    return 10**math.fsum(c*math.log10(t)**i for i, c in enumerate(coefficients))


def table():
    rows = [f"{t},{curve(t, K)},{curve(t, CP)}" for t in range(80, 121, 5)]
    return dict(kind="material_table", source=SOURCE, reference_K=100, density_kg_m3=2700,
                csv_text="T_K,conductivity_W_mK,cp_J_kgK\n"+"\n".join(rows))


def link():
    mesh = solve(dict(kind="mesh", frame="bench", shape=[8, 1, 1], size_m=[.08, .01, .01]))
    hot, cold = (mesh["node_sets"][name] for name in ("x+", "x-"))
    model = dict(nodes_m=mesh["nodes_m"], tetrahedra=mesh["tetrahedra"], frame="bench",
                 fixed=[3*i+j for i in cold for j in range(3)],
                 material_ids=[0]*len(mesh["tetrahedra"]), materials=[dict(E_Pa=7e10, nu=.3)])
    return dict(kind="assembly", structure=model, absorption=None, triangles=[], observe=hot,
                metadata=table(), fixed_K={str(i): 80 if i in cold else 120 for i in hot+cold},
                reference_K=100, **solve(table())["steady"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", choices=["link", "table"])
    arg = parser.parse_args().emit
    if arg:
        print(json.dumps(link() if arg == "link" else table()))
    else:
        result = solve(link())
        q = sum(max(0, p) for p in result["sink_W"])
        ref = .0001/.08*quad(curve, 80, 120, args=(K,))[0]
        fit = .0001/.08*40*solve(table())["steady"]["conductivity_W_mK"][0]
        print(dict(reference_W=ref, affine_W=fit, solid_W=q, balance_W=result["balance_W"]))
