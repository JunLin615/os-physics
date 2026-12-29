"""Two globally distinct material laws can fit every restrained thermal force."""
import argparse
import json

from os_physics import solve
from os_physics.identify import solve as fit


def case(mode="free"):
    mesh = solve(dict(kind="mesh", frame="bench", shape=[1]*3, size_m=[.01]*3))
    sets = mesh["node_sets"]
    fixed = [3*i+d for d, axis in enumerate("xyz") for i in sets[axis+"-"]]
    tip = sets["z+"][0]
    mat = dict(E_Pa=70e9, nu=.23, alpha_per_K=1e-5,
               stiffness_law=dict(slope_per_K=0., range_delta_K=[-30., 30.]),
               alpha_law=dict(slope_per_K2=0., range_delta_K=[-30., 30.]))
    bindings = {"structure/materials/0/stiffness_law/slope_per_K": "b",
                "structure/materials/0/alpha_law/slope_per_K2": "c"}
    experiments = []
    for change, locked in ((-20., True), (10., True), (20., True), (10., False), (-25., False)):
        structure = dict(frame="bench", nodes_m=mesh["nodes_m"], tetrahedra=mesh["tetrahedra"],
                         materials=[mat], material_ids=[0]*6,
                         fixed=fixed+([3*i+2 for i in sets["z+"]] if locked else []),
                         force_sections=dict(mid=dict(origin_m=[0., 0., .005], normal=[0., 0., 1.],
                                                     side="plus")))
        model = dict(kind="assembly", structure=structure, reference_K=300.,
                     fixed_K={str(i): 300+change for i in range(8)}, conductivity_W_mK=[4.],
                     absorption=None, triangles=[], observe=sets["z+"])
        strain = 1e-5*change*(1+.004*change)
        if locked:
            path = "structure/force_sections/mid/force_N/2"
            value, sigma = -70e9*(1-.006*change)*1e-4*strain, 1.
        else:
            path = f"structure/displacement_m/{tip}/2"
            value, sigma = .01*strain, 2e-9
        experiments.append(dict(name=f"{'fixed' if locked else 'free'} {change}", model=model,
                                bindings=bindings, holdout=not locked and (mode != "free" or change < 0),
                                observations=[dict(path=path, value=value, sigma=sigma)]))
    initial = dict(b=-.005, c=6e-8) if mode == "near" else dict(b=.003, c=-1e-7)
    return dict(source="synthetic constrained ramps with 1 N and free lengths with 2 nm errors",
                initial=initial, slope_scales=dict(b=.005, c=1e-7), experiments=experiments,
                profiles=dict(b=[-.006, .004]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    modes = ["near", "swapped", "free"]
    parser.add_argument("--emit", choices=modes)
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(case(args.emit)))
    else:
        for mode in modes:
            r = fit(**case(mode))
            print(json.dumps(dict(mode=mode, rank=r["rank"], estimates=r["estimates"],
                                  chi_square=r["chi_square"], cold_error_nm=1e9*r["holdout"][-1]["error"],
                                  profile=[p["delta_chi_square"] for p in r["profiles"]["b"]])))
