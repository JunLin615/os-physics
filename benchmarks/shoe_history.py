"""Emit a synthetic stop_starts history with a watched node."""
import argparse
import json

from .shoe_restart import coupon


def request(gap_um=5.15, halvings=1):
    model, node = coupon(gap_m=gap_um*1e-6)
    return dict(model=model, initial_Pa=[0., 1e6], watch_node=node, halvings=halvings,
                restart=dict(depth=2, spread_K=1e-6, spread_N=1e-4))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gap-um", type=float, default=5.15)
    parser.add_argument("--halvings", type=int, default=1)
    parser.add_argument("--reversal-point", action="store_true")
    args = parser.parse_args()
    case = request(args.gap_um, args.halvings)
    if args.reversal_point:
        del case["watch_node"]
        case["watch_point"] = dict(point_m=[.02, .0049, .0037], tolerance_m=1e-10)
        case["model"]["times_s"] = [0., .5, 1.]
        case["model"]["stop_feedback"]["bath_K"] = [290., 320.]
    print(json.dumps(case, allow_nan=False))
