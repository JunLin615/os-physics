"""Synthetic displacement detector with a response break inside a gate."""
import argparse
import json

from .base_probe_end_logs import request as logs


def request(radius_nm=1.):
    data = logs(0.)
    group = data["density_groups"]["pair"]
    del group["zero_radius_m"]
    group["sample_standards"] = dict(
        indicated_m=[[-120.e-6, -40.e-6], [-50.e-6, 0.], [40.e-6, 40.e-6]],
        reference_m=[[-120.2e-6, -40.e-6], [-50.1e-6, 0.], [39.8e-6, 40.e-6]],
        radius_m=[[radius_nm*1.e-9]*2]*3)
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--radius-nm", type=float, default=1.)
    print(json.dumps(request(parser.parse_args().radius_nm), allow_nan=False))
