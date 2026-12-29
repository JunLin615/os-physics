"""Separate negative axial thermal expansion from modulus using compression."""
import argparse
import json

from os_physics import solve
from os_physics.identify import solve as fit


def case(compression=True):
    mesh = solve(dict(kind="mesh", frame="bench", shape=[1]*3, size_m=[.01]*3))
    sets = mesh["node_sets"]
    fixed = [3*i+d for d, axis in enumerate("xyz") for i in sets[axis+"-"]]
    tip = sets["z+"][0]
    material = dict(E_Pa=65e9, nu=.23, principal_expansion=dict(
        axes=[[1, 0, 0], [0, 1, 0], [0, 0, 1]], alpha_per_K=[1e-5, 1e-5, 0.]))
    force = "structure/force_sections/mid/force_N/2"
    height = f"structure/displacement_m/{tip}/2"

    def run(name, temperature, value, held):
        locked = name == "locked"
        structure = dict(frame="bench", nodes_m=mesh["nodes_m"], tetrahedra=mesh["tetrahedra"],
                         materials=[material], material_ids=[0]*6,
                         fixed=fixed+([3*i+2 for i in sets["z+"]] if locked else []),
                         force_sections=dict(mid=dict(origin_m=[0., 0., .005], normal=[0., 0., 1.],
                                                     side="plus")))
        if name == "compression":
            structure["tractions"] = [[face, dict(pressure_Pa=1e6)] for face in mesh["faces"]["z+"]]
        model = dict(kind="assembly", structure=structure, reference_K=300.,
                     fixed_K={str(i): temperature for i in range(8)}, conductivity_W_mK=[4.],
                     absorption=None, triangles=[], observe=sets["z+"])
        bindings = {"structure/materials/0/E_Pa": "modulus"}
        if name != "compression":
            bindings["structure/materials/0/principal_expansion/alpha_per_K/2"] = "axial"
        return dict(name=name, model=model, bindings=bindings, holdout=held,
                    observations=[dict(path=force if locked else height, value=value,
                                       sigma=1.4 if locked else 1e-9)])

    return dict(source="synthetic uniform coupon, independent 1.4 N and 1 nm uncertainties",
                initial=dict(modulus=65e9, axial=-1.8e-6), slope_scales=dict(axial=1e-6),
                diagnose_null=True, experiments=[
                    run("locked", 310., 140., False),
                    run("compression", 300., -.01*1e6/70e9, not compression),
                    run("free", 280., 4e-7, True)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", choices=["locked", "both"])
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(case(args.emit == "both")))
    else:
        for compression in (False, True):
            result = fit(**case(compression))
            print(json.dumps({k: result[k] for k in ("estimates", "rank", "std", "holdout")}))
