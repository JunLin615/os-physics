"""Can one thermometer cancel a common offset when setting the stress-free datum?"""
import argparse
import json

from os_physics.identify import solve as fit

if __package__:
    from .gauge_drift import case as calibration
else:
    from gauge_drift import case as calibration


def case(mode="common"):
    data = calibration()
    data["source"] += ", independent 0.02 K repeatability and 0.2 K thermometer bias"
    data["initial"].update(alpha=20e-6, drift=-2e-6, reference=300.)
    for i, run in enumerate(data["experiments"]):
        run["bindings"]["reference_K"] = "reference"
        gauge = run["model"]["structure"]["strain_gauges"]["grid"]
        gauge["calibration"]["range_delta_K"] = [-15.,15.]
        if run["holdout"]:
            continue  # independent, precisely controlled cold baths
        label = f"bath{i}"
        fixed = run["model"]["fixed_K"]
        data["initial"][label] = fixed["0"]
        for node in fixed:
            run["bindings"]["fixed_K/"+node] = label
        run["observations"].append(dict(path="temperature_K/0", value=fixed["0"], sigma=.02,
                                        shared=dict(probe=.2)))
        if i == 0:
            sensor = "probe" if mode == "common" else "referenceProbe"
            run["observations"].append(dict(path="input/reference_K", value=300., sigma=.02,
                                            shared={sensor: .2}))
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    modes = ["common", "separate"]
    parser.add_argument("--emit", choices=modes)
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(case(args.emit)))
    else:
        for mode in modes:
            r = fit(**case(mode))
            print(json.dumps(dict(mode=mode, rank=r["rank"], std=r["std"][:4],
                                  cold=[row["parameter_std"] for row in r["holdout"]])))
