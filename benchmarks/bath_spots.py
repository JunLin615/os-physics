"""Fit two bath coefficients, conductivity and shear from side patches and bow."""
import argparse
from copy import deepcopy
import json

import numpy as np

from os_physics import solve

if __package__:
    from .bath_slope_fit import case as slope_case
else:
    from bath_slope_fit import case as slope_case


def temperatures(bottom, top, watts):
    """Exact steady face temperatures for a uniform lower heater on 1 mm²."""
    lower = bottom + watts/(1e-6*24000)
    drop = (lower-top)/7  # series resistances lower film : slab : upper film = 1:4:2
    return lower-drop, top+2*drop


def reference():
    if __package__:
        from .bath_hex import hexahedra
    else:
        from bath_hex import hexahedra
    for baths, i in [((307, 301), 0), ((298, 308), 1)]:
        rise = np.array(temperatures(*baths, 0))-300
        z = hexahedra(8, 6, 2e14, rise)
        yield float((2*z[2]-z[i]-z[4-i])/(.5-.25*i))


def case(layers=4, order=2, shift_um=0., heater=True):
    if not np.isfinite(shift_um) or abs(shift_um) > 100:
        raise ValueError("use a common sensor shift within ±100 µm")
    runs = slope_case(layers, order)["experiments"]
    # The slope benchmark shares one model across two readings.
    runs[1]["observations"][0]["value"] = 2.637712976317027e-05  # --reference
    runs[1]["model"] = deepcopy(runs[1]["model"])
    if heater:
        warm = deepcopy(runs[0])
        warm.update(name="heater", observations=[])
        runs.append(warm)
    mesh = solve(dict(kind="mesh", frame="bench", shape=[4,4,layers],
                      size_m=[.001]*3, mirror_axes="xyz"))
    for run, (bottom, top, watts) in zip(runs, [(307,301,0), (298,308,0), (300,300,.048)]):
        model = run["model"]
        run["bindings"].update({"thermal_baths/0/h_W_m2K": "lower",
                                "thermal_baths/1/h_W_m2K": "upper",
                                "conductivity_W_mK/0": "k"})
        for bath, t in zip(model["thermal_baths"], (bottom, top)):
            bath["bath_K"] = t
        if watts:
            # Equal-area triangle centroids integrate a constant flux against P1.
            points = np.array(mesh["nodes_m"])[model["triangles"]].mean(axis=1)
            model["absorption"].update(source="uniform heater", points_m=points.tolist(),
                                       power_W=[watts/len(points)]*len(points), total_W=watts)
        lower, upper = temperatures(bottom, top, watts)
        model["thermometers"] = {}
        for name, z in [("low", .25), ("high", .75)]:
            sensor = dict(frame="bench", faces=mesh["faces"]["y-"], triangles=[[0,2,1]],
                          response=[1,1,1], nodes_m=[[x*.001, 0., (z+dz)*.001] for x, dz in
                                                       [(.3,-.05), (.7,-.05), (.5,.1)]])
            model["thermometers"][name] = sensor
            value = lower + (z+shift_um*.001)*(upper-lower)
            run["observations"].append(dict(path=f"thermometers/{name}/temperature_K",
                                            value=value, sigma=.005, shared={"zero": .003}))
        if run["holdout"]:
            # Independent registration and zero on the opposite side.
            model["thermometers"]["check"] = dict(
                frame="bench", faces=mesh["faces"]["y+"], triangles=[[0,1,2]],
                response=[1,1,1], nodes_m=[[.0003,.001,.00045], [.0007,.001,.00045],
                                           [.0005,.001,.0006]])
            run["observations"].append(dict(path="thermometers/check/temperature_K",
                                            value=(lower+upper)/2, sigma=.005))
    return dict(source=f"Synthetic series resistance and Q2 8x8x6. Low/high spots shifted "
                       f"{shift_um} um. Assigned 5 mK, common 3 mK and 50 nrad. No noise.",
                initial=dict(lower=22000., upper=13000., k=5.5, shear=1.8e14),
                experiments=runs, diagnose_null=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", action="store_true")
    parser.add_argument("--layers", type=int, default=4)
    parser.add_argument("--order", type=int, default=2)
    parser.add_argument("--shift-um", type=float, default=0.)
    parser.add_argument("--no-heater", action="store_true")
    args = parser.parse_args()
    result = list(reference()) if args.reference else case(
        args.layers, args.order, args.shift_um, not args.no_heater)
    print(json.dumps(result, allow_nan=False))
