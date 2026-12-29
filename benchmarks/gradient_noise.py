"""Propagate thermometer errors into conductivity from one signed section power."""
import argparse
import json

from os_physics.identify import solve as fit

if __package__:
    from .section_bias import study
else:
    from section_bias import study


def case(n=4, mode="shared"):
    data = study(n, "mean")
    if mode == "exact":
        return data
    data["source"] = f"synthetic, 2 mW meter, 20 mK independent thermometers, 0.1 K {mode} zero"
    run = data["experiments"][0]
    model = run["model"]
    levels = sorted({p[2] for p in model["structure"]["nodes_m"]})
    for i, p in enumerate(model["structure"]["nodes_m"]):
        location = levels.index(p[2])-n//2
        if abs(location) > 1:
            continue
        name = ("lower", "centre", "upper")[location+1]
        run["bindings"][f"fixed_K/{i}"] = name
        if name not in data["initial"]:
            reading = model["fixed_K"][str(i)]
            data["initial"][name] = reading
            run["observations"].append(dict(path=f"temperature_K/{i}", value=reading,
                                            sigma=.02, shared={"zero" if mode == "shared" else name: .1}))
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    modes = ("exact", "shared", "independent")
    parser.add_argument("--emit", type=int)
    parser.add_argument("--mode", choices=modes, default="shared")
    args = parser.parse_args()
    if args.emit is not None:
        print(json.dumps(case(args.emit, args.mode)))
    else:
        for n in (4, 8, 16):
            for mode in modes:
                r = fit(**case(n, mode))
                print(json.dumps(dict(n=n, mode=mode, k=r["estimates"][0], std=r["std"][0],
                                      held_std_W=r["holdout"][0]["prediction_std"])))
