"""Transfer conductivity calibration uncertainty to a constrained thermal rail."""
import argparse
import json

from os_physics import solve
from os_physics.identify import solve as fit

if __package__:
    from .weak_gradient import case as calibration
else:
    from weak_gradient import case as calibration


def rail(n, order):
    mesh = solve(dict(kind="mesh", frame="bench", shape=[n]*3, size_m=[.01]*3))
    sets = mesh["node_sets"]
    fixed = [3*i+d for i in sets["z-"] for d in (0, 2)]
    fixed.extend(3*i+1 for i in sets["y-"]+sets["y+"])
    mat = dict(E_Pa=7e10, nu=0., principal_expansion=dict(
        axes=[[1, 0, 0], [0, 1, 0], [0, 0, 1]], alpha_per_K=[0., 2e-5, 1e-5]))
    structure = dict(frame="bench", order=order, nodes_m=mesh["nodes_m"],
                     tetrahedra=mesh["tetrahedra"], material_ids=[0]*(6*n**3),
                     materials=[mat], fixed=fixed, force_sections=dict(
                         mid=dict(origin_m=[0., .005, 0.], normal=[0., 1., 0.], side="plus")))
    heater = dict(faces=mesh["faces"]["x+"], inward_W_m2=4000., gradient_W_m3=[0.]*3,
                  origin_m=[0.]*3, source="synthetic")
    model = dict(kind="assembly", structure=structure, reference_K=300., fixed_K={str(i): 300. for i in sets["x-"]},
                 additional_sources=dict(heater=dict(surface_flux=heater)), conductivity_W_mK=[4.],
                 absorption=None, triangles=[], observe=sets["z+"])
    i, j = [mesh["nodes_m"].index([x, 0., .01]) for x in (0., .01)]
    paths = [f"structure/chord_y_rad/{i}/{j}"] + [
        f"structure/force_sections/mid/{prefix}{key}"
        for prefix in ("", "nodal_") for key in ("force_N/1", "moment_Nm/2")]
    return dict(name="rail", model=model, bindings={"conductivity_W_mK/0": "k"},
                readings=[dict(path=path) for path in paths])


def case(n, order):
    data = calibration(2.)
    del data["profiles"]
    data["forecasts"] = [rail(n, order)]
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", nargs=2, type=int)
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(case(*args.emit)))
    else:
        for n, order in ((2, 1), (4, 1), (2, 2)):
            result = fit(**case(n, order))
            print(json.dumps(dict(n=n, order=order, readings=[
                [r["predicted"], r["parameter_std"]] for r in result["forecasts"]])))
