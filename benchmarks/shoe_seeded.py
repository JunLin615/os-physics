"""Check continuous two-step recovery using independently computed trial temperatures."""
import argparse
import json

from os_physics import solve
from .shoe_folds import coupon
from .shoe_paths import study
from .shoe_tree import FAILURES


def request(dt, first_K, second_s=.1):
    data = coupon()
    data["times_s"] = [0., dt, dt+second_s]
    data["stop_feedback"]["first_trial_K"] = [300., first_K]*4
    return data


def compare():
    paths = study()
    dt = paths["first_dt_s"]
    for branch in paths["branches"]:
        first = branch["first"]["end_K"]
        for trial in branch["continuations"]:
            if "expected" not in trial:
                yield dict(first_K=first, unresolved=trial["unresolved"])
                continue
            h = trial["dt_s"]
            for offset in ((0., -.001, .001) if h == .1 else (0.,)):
                row = dict(first_K=first, second_s=h, perturbation_K=offset)
                try:
                    fields = solve(request(dt, first+offset, h))
                    temperatures = [values[1] for values in fields["history_K"]]
                    row.update(right_K=temperatures,
                               first_difference_K=temperatures[1]-first,
                               second_difference_K=temperatures[2]-trial["expected"]["end_K"],
                               imbalance_J=[r["imbalance_J"] for r in fields["intervals"]],
                               iterations=[len(r["stop_feedback"]["trace_Pa"])
                                           for r in fields["intervals"]])
                except FAILURES as exc:
                    row["unresolved"] = str(exc)
                yield row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", choices=["lower", "upper"])
    args = parser.parse_args()
    if args.emit:
        paths = study()
        branch = paths["branches"][int(args.emit == "upper")]
        print(json.dumps(request(paths["first_dt_s"], branch["first"]["end_K"]), allow_nan=False))
    else:
        for result in compare():
            print(json.dumps(result, allow_nan=False))
