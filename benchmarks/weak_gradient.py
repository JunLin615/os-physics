"""Compare local uncertainty and nuisance-refitted power profiles at weak contrast."""
import argparse
import json

from os_physics.identify import solve as fit

if __package__:
    from .section_bias import study
else:
    from section_bias import study


def case(delta=.2):
    data = study(2, "mean")
    run = data["experiments"][0]
    model = run["model"]
    del model["conductivity_law"]
    del data["experiments"][1]["model"]["conductivity_law"]
    data["experiments"][1]["observations"][0]["sigma"] = .0002
    data["source"] = "synthetic 1 cm cube with 0.1 K thermometers and 0.2 mW power error"
    data["profiles"] = {"k": [.5, 2., 4., 8., 16., 100.]}
    run["name"] = "weak"
    run["observations"][0].update(value=-.04*delta, sigma=.0002)
    for i, point in enumerate(model["structure"]["nodes_m"]):
        if point[2] == .005:
            del model["fixed_K"][str(i)]
            continue
        name = "hot" if point[2] > 0 else "cold"
        run["bindings"][f"fixed_K/{i}"] = name
        value = 300+delta if name == "hot" else 300.
        model["fixed_K"][str(i)] = value
        if name not in data["initial"]:
            data["initial"][name] = value
            run["observations"].append(dict(path=f"temperature_K/{i}", value=value, sigma=.1))
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", type=float)
    args = parser.parse_args()
    if args.emit is not None:
        print(json.dumps(case(args.emit)))
    else:
        for delta in (.2, 2.):
            result = fit(**case(delta))
            print(json.dumps(dict(delta_K=delta, std=result["std"][0], profile=result["profiles"]["k"])))
