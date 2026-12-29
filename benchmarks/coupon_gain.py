"""Separate a common load-cell gain from the section of a restrained coupon."""
import argparse
import json

from os_physics import solve

if __package__:
    from .coupon_fit import case as base
else:
    from coupon_fit import case as base


def case(anchor="gain"):
    req = base()
    req["initial"]["gain"] = 1.
    req["profiles"] = {"gain":[1.,1.02,1.04]}
    for run in req["experiments"]:
        run["bindings"]["restraint/force_gain"] = "gain"
        run["model"]["restraint"]["force_gain"] = 1.02
        budget = solve(run["model"])["restraint"]
        obs = run["observations"][0]
        obs.update(path="restraint/indicated_N/0", value=1.02*obs["value"], sigma=1.02,
                   shared={name: effects[0] for name, effects in budget["indicated_shared_N"].items()})
    rows = req["experiments"][0]["observations"]
    if anchor == "gain":
        rows.append(dict(path="input/restraint/force_gain", value=1.02, sigma=.002))
    elif anchor == "area":
        rows.append(dict(path="input/restraint/area_m2/0", value=1e-4, sigma=2e-7))
    elif anchor != "none":
        raise ValueError("use gain, area or none")
    return req


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--anchor", choices=["none","gain","area"], default="gain")
    print(json.dumps(case(parser.parse_args().anchor)))
