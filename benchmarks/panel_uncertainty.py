"""Change the allowed error of each pure response at fixed measured intervals."""
import argparse
import json
from pathlib import Path

from os_physics.panel_partition import solve


def cases(radius):
    path = Path(__file__).resolve().parents[1]/"studies"/"panel_partition.json"
    case = json.loads(path.read_text())
    errors = {key: [radius]*3 for key in case["responses_K"]}
    for mode in (False, True):
        yield dict(**case, response_errors_K=errors, require_all=mode)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--radii-K", type=float, nargs="+", default=[0., .0002, .0003])
    parser.add_argument("--bias-K", nargs=2, type=float)
    args = parser.parse_args()
    for radius in args.radii_K:
        for case in cases(radius):
            print(json.dumps(dict(radius_K=radius, **solve(**case, shared_bias_K=args.bias_K)), allow_nan=False))
