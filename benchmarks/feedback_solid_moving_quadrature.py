"""Reclip and rebalance moving prism candidates at different quadrature orders."""
import argparse
import json

from .feedback_solid_moving_search import search


def study(n=4, depth=2, watts=3.4777366, order=3, targets=(4, 5, 7), rises=(7., 13., 13.8)):
    source = search(n, depth, order, watts, rises)
    seeds = [r["temperature_K"] for r in source["candidates"]]
    rows = []
    for target in targets:
        try:
            if not seeds:
                raise ValueError("no moving candidates to transfer")
            row = search(n, depth, target, watts, (), nodal_seeds=seeds)
            for trial, seed in zip(row["trials"], source["candidates"], strict=True):
                if "frozen_absorbed_W" in trial:
                    trial["frozen_shift_W"] = trial["frozen_absorbed_W"]-seed["absorbed_W"]
                if "candidate" in trial:
                    state = row["candidates"][trial["candidate"]]
                    trial["peak_shift_K"] = state["peak_K"]-seed["peak_K"]
            rows.append(row)
        except (ValueError, RuntimeError, ArithmeticError) as exc:
            rows.append(dict(order=target, unresolved=str(exc)))
    return dict(source=source, targets=rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n", type=int, default=4)
    p.add_argument("--depth", type=int, default=2)
    p.add_argument("--order", type=int, default=3)
    p.add_argument("--watts", type=float, default=3.4777366)
    p.add_argument("--targets", type=int, nargs="+", default=[4, 5, 7])
    p.add_argument("--rises", type=float, nargs="+", default=[7., 13., 13.8])
    print(json.dumps(study(**vars(p.parse_args())), allow_nan=False))
