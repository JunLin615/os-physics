"""A shared thermometer bias can survive changes in the material fit interval."""
import argparse
import json

if __package__:
    from .curve_variants import case as base
else:
    from curve_variants import case as base


def case(mode="reference"):
    data = base()
    data["source"] = "Synthetic +0.25 K bias on one final-temperature probe, independent 87 K load"
    for run in data["experiments"]:
        if run["name"] == "87K":
            # Independently controlled and measured final temperature.
            del run["observations"][0]["shared"]
            continue
        model = run["model"]["restraint"]
        model["final_K"][0] += .25
        if mode != "ignored":
            model["thermometer_bias_K"] = 0.
            run["bindings"]["restraint/thermometer_bias_K"] = "bias"
            data["initial"]["bias"] = 0.
            if mode == "reference" and run["name"] == "89K":
                run["observations"].append(dict(path="restraint/corrected_K/0", value=89., sigma=.01,
                                                shared=dict(probe=.005)))
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=["ignored","free","reference"], default="reference")
    print(json.dumps(case(parser.parse_args().mode)))
