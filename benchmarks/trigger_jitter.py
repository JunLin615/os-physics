"""Synthetic synchronous common-motion rejection with dual probe timing noise."""
import argparse
import json

from os_physics import solve
from angle_stability import setup


def case(sigma):
    obj = setup(512.)
    obj["source"] = "Equal common displacement at both probes"
    spec = obj["cross_spectrum"]
    spec["inputs"][0]["transfer"] = [[0, 1, 0, 1, 0], [1024, 1, 0, 1, 0]]
    spec["sampling"].update(jitter_std_s=sigma, lag_samples=[0, 1])
    return obj


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", action="store_true")
    if parser.parse_args().emit:
        print(json.dumps(case([2.e-5, 5.e-6, 5.e-6])))
    else:
        for offsets in ([2.e-5, 0., 0.], [2.e-5, 5.e-6, 5.e-6], [2.e-5, 0., 2.e-5]):
            out = solve(case(offsets))["sampling"]
            print(json.dumps(dict(sigma_s=offsets, rms_rad=out["linear_rms_rad"],
                                  eight_sample=out["averages"][-1])))
