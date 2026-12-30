"""Synthetic two-axis scale and zero check using two displacement standards."""
import argparse
import json

from .base_probe_ends import request as direct


def request(radius_nm):
    data = direct()
    for key, p in data["relative_probes"].items():
        scale = 1.01 if key == "z" else .99
        p["observed_ends_m"] = [[v*scale+2.e-7 for v in row] for row in p["observed_ends_m"]]
    data["density_groups"]["pair"]["standards"] = dict(
        indicated_m=[[-60.4e-6, -9.7e-6], [2.e-7, 10.1e-6]],
        reference_m=[[-60.e-6, -10.e-6], [0., 10.e-6]],
        radius_m=[[radius_nm*1.e-9]*2]*2)
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--radius-nm", type=float, default=1.)
    print(json.dumps(request(parser.parse_args().radius_nm), allow_nan=False))
