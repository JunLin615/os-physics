"""A noncoaxial expansion derivative can load a clamp in the same direction on cooling."""
import argparse
from copy import deepcopy
import json
from math import sqrt

from os_physics.identify import solve as fit

if __package__:
    from .axis_alignment import case as alignment
else:
    from axis_alignment import case as alignment


def case(rotate=True):
    base = alignment()["experiments"][1]["model"]
    structure = base["structure"]
    material = structure["materials"][0]
    material["stiffness_law"] = dict(slope_per_K=-.006, range_delta_K=[-25., 25.])
    material["alpha_law"] = dict(slope_per_K2=[4e-7, 0., 0.], range_delta_K=[-25., 25.])
    initial = dict(first=4e-7, second=0.)
    prefix = "structure/materials/0/alpha_law/"
    bindings = {prefix+"slope_per_K2/0": "first", prefix+"slope_per_K2/1": "second"}
    if rotate:
        material["alpha_law"].update(axes=[[1, 0, 0], [0, 1, 0], [0, 0, 1]], rotvec_rad=[0., 0., 0.])
        initial["angle"] = .2
        bindings[prefix+"rotvec_rad/2"] = "angle"
    points = structure["nodes_m"]
    x, y = points.index([.01, 0., 0.]), points.index([0., .01, 0.])
    # Known alpha0 along structure x,y. For the derivative, Sxx=4e-7,
    # Syy=0, Sxy=2 sqrt(3) e-7. The pins assign engineering shear to x.
    values = [(x, 0, 1.2e-6), (y, 1, 2e-7), (y, 0, 2*sqrt(3)*1e-7)]
    measurements = [dict(path=f"structure/displacement_m/{i}/{j}", value=v, sigma=2e-9)
                    for i, j, v in values]
    runs = [dict(name="free", model=base, holdout=False, bindings=bindings, observations=measurements)]
    for change in (10, -10):
        model = deepcopy(base)
        model["fixed_K"] = {str(i): 300.+change for i in range(8)}
        model["structure"].update(fixed=list(range(24)), force_sections={
            "mid": dict(origin_m=[0., .005, 0.], normal=[0., 1., 0.], side="plus")})
        shear = -70e9/(2*1.23)*(1-.006*change)*2*sqrt(3)*1e-7*change**2
        runs.append(dict(name=f"clamp {change}", model=model, holdout=True, bindings=bindings,
                         observations=[dict(path="structure/force_sections/mid/force_N/0",
                                            value=shear*1e-4, sigma=1.)]))
    return dict(source="synthetic free displacement and clamped shear, independent 2 nm and 1 N errors",
                initial=initial, slope_scales=dict(first=1e-7, second=1e-7), experiments=runs)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", choices=["coaxial", "rotate"])
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(case(args.emit == "rotate")))
    else:
        for rotate in (False, True):
            result = fit(**case(rotate))
            print(json.dumps(dict(estimates=result["estimates"], chi_square=result["chi_square"],
                                  shear_N=[row["predicted"] for row in result["holdout"]])))
