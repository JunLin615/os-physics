"""Synthetic guide with a transverse jump in the two stop stiffnesses."""
import json
from .guide_panels import study


def run(order, ratios):
    config = dict(cuts=["1/2", "11/20", "3/5"], weights=[0, -1, 1, 0],
                  depth=5, include_work=True)
    return study(order, cuts=("3/8", "5/8"), shared=True, strips=config, ratios=ratios)


if __name__ == "__main__":
    for ratios in (("1/2", 1, 2), (2, 1, "1/2")):
        for p in (5, 8):
            print(json.dumps(run(p, ratios), default=str, allow_nan=False), flush=True)
