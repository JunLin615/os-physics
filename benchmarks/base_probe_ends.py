"""Synthetic raw gates with an optional common shift in one channel."""
import argparse
import json

from .base_probe_vector import request as vector


def request(bias_nm=0.):
    data = vector(1.)
    data["source"] = "Synthetic rounded means at both ends of a detector translation"
    for key, pair in [
        ("z", [[-1518, -55871, -48613], [-1548, -56530, -49605]]),
        ("x", [[228, 9749, 8387], [195, -5711, -9014]]),
    ]:
        spec = data["relative_probes"][key]
        del spec["observed_change_m"]
        offset = bias_nm if key == "z" else 0.
        spec["observed_ends_m"] = [[(v+offset)*1.e-9 for v in row] for row in pair]
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bias-nm", type=float, default=0.)
    print(json.dumps(request(parser.parse_args().bias_nm), allow_nan=False))
