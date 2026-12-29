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
    print(json.dumps(request(**vars(parser.parse_args())), allow_nan=False))
