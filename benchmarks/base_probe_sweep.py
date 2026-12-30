"""Traverse a tetrahedral end face using one translated rectangular aperture."""
import argparse
import json

from .base_probe_mesh import case


def request(n=1, graded=False):
    data = case([2*n, n, n], "")
    probe = data["relative_probes"]["side"]
    del probe["point_m"], probe["truncation_bound"]
    probe.update(patch_m=[[.2, .01, .07], [.2, .03, .07], [.2, .01, .09]],
                 sweep_uv=[3., -3.], windows_s=[[.002, .009], [.009, .03], [.03, .04]])
    if graded:
        probe["response_uv"] = dict(u=[0., 1.], v=[0., 1.], values=[[0., 0.], [0., 4.]])
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=1)
    parser.add_argument("--graded", action="store_true")
    print(json.dumps(request(**vars(parser.parse_args())), allow_nan=False))
