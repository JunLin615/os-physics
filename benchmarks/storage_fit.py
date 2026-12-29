"""Resolve two affine heat capacities by changing the volume split."""
import argparse
import json

from os_physics import solve
from os_physics.identify import solve as fit


def coupon(split, start, end):
    mesh = solve(dict(kind="mesh", frame="bench", shape=[2, 1, 1], size_m=[.01]*3))
    points = mesh["nodes_m"]
    cut = .01*split
    for p in points:
        if 0 < p[0] < .01:
            p[0] = cut
    cells = mesh["tetrahedra"]
    ids = [int(any(points[i][0] > cut for i in cell)) for cell in cells]
    structure = dict(frame="bench", nodes_m=points, tetrahedra=cells,
                     materials=[dict(E_Pa=7e10, nu=.23)]*2, material_ids=ids,
                     fixed=[3*i+j for i in mesh["node_sets"]["z-"] for j in range(3)])
    limits = dict(reference_K=[300]*2, range_K=[[275, 330]]*2)
    return dict(kind="assembly", structure=structure, reference_K=300, absorption=None,
                triangles=[], observe=mesh["node_sets"]["z+"], times_s=[0, 1],
                initial_K=[start]*len(points), fixed_K={str(i): [start, end] for i in range(len(points))},
                conductivity_W_mK=[5, 5], capacity_J_m3K=[2e6]*2,
                capacity_law=dict(**limits, slope_J_m3K2=[0., 0.]),
                conductivity_law=dict(**limits, slope_W_mK2=[0., 0.]))


def study(second=True):
    experiments = []
    for split, held in ((.5, False), (.75, not second), (.25, True)):
        runs = [(300, 320), (300, 280)] if split != .25 else [(325, 295)]
        for start, end in runs:
            t = (start+end)/2-300
            energy = (end-start)*(split*(2+.01*t)+(1-split)*(3-.02*t))
            model = coupon(split, start, end)
            bindings = {"capacity_J_m3K/0": "a", "capacity_J_m3K/1": "b",
                        "capacity_law/slope_J_m3K2/0": "da", "capacity_law/slope_J_m3K2/1": "db"}
            experiments.append(dict(name=f"split {split} to {end}", model=model, holdout=held,
                                    bindings=bindings, observations=[
                                        dict(path="intervals/0/stored_J", value=energy, sigma=.02)]))

    # Prescribed linear gradient across the first material only. Midpoint
    # section temperature is exact for the affine trial field.
    for mid, held in ((290, False), (310, False), (305, True)):
        model = coupon(.5, 300, 300)
        for i, p in enumerate(model["structure"]["nodes_m"]):
            model["fixed_K"][str(i)][1] = mid + 1000*(p[0]-.0025)
        model["heat_sections"] = dict(a=dict(origin_m=[.0025, 0, 0], normal=[1, 0, 0], side="plus"))
        experiments.append(dict(name=f"gradient {mid}", model=model, holdout=held,
                                bindings={"conductivity_W_mK/0": "k", "conductivity_law/slope_W_mK2/0": "dk"},
                                observations=[dict(path="heat_sections/a/net_W",
                                                   value=-.1*(6-.04*(mid-300)), sigma=.002)]))
    # Unit-right tetrahedron scaled to 1 mm. Three nodes reach 320 K,
    # one free tip at 300+u K. Divide its implicit balance by volume:
    # (2e6+5000*u)*u/4 = .1*(6-.04*(60+u)/4)*(20-u)/1e-6.
    from math import sqrt
    u = 2*10.8e6/(1060000+sqrt(1060000**2+4*250*10.8e6))
    limits = dict(reference_K=[300], range_K=[[275, 330]])
    tip = dict(kind="assembly", structure=dict(
        frame="bench", nodes_m=[[0, 0, 0], [.001, 0, 0], [0, .001, 0], [0, 0, .001]],
        tetrahedra=[[0, 1, 2, 3]], material_ids=[0], materials=[dict(E_Pa=7e10, nu=.23)],
        fixed=[0, 1, 2, 4, 5, 8]), reference_K=300, absorption=None, triangles=[], observe=[0, 1, 2],
        times_s=[0, .1], initial_K=[300]*4, fixed_K={str(i): [300, 320] for i in range(3)},
        conductivity_W_mK=[5], capacity_J_m3K=[2e6],
        capacity_law=dict(**limits, slope_J_m3K2=[0.]),
        conductivity_law=dict(**limits, slope_W_mK2=[0.]))
    experiments.append(dict(name="tip", model=tip, holdout=True,
                            bindings={"capacity_J_m3K/0": "a", "capacity_law/slope_J_m3K2/0": "da",
                                      "conductivity_W_mK/0": "k", "conductivity_law/slope_W_mK2/0": "dk"},
                            observations=[dict(path="temperature_K/3", value=300+u, sigma=.01)]))
    return dict(source="synthetic exact ramps and affine gradients, independent 20 mJ, 2 mW and 10 mK errors",
                initial=dict(a=2.2e6, b=2.8e6, da=0., db=0., k=5., dk=0.),
                slope_scales=dict(da=1e4, db=1e4, dk=.05), diagnose_null=True,
                experiments=experiments)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", choices=["one", "both"])
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(study(args.emit == "both")))
    else:
        for second in (False, True):
            result = fit(**study(second))
            print(json.dumps({k: result[k] for k in ("rank", "estimates", "std", "holdout")}))
