"""Follow each side of the warm turn to a common absolute duration."""
import argparse
import json

import numpy as np

from .shoe_face import equations, study
from .shoe_split_turn import continuation, correct
from .shoe_tree import FAILURES
from .shoe_switch import compare
from .shoe_turn import substitute


def absolute(warm_K, step_s=5., divisions=1, fraction=.5):
    if not 0 < step_s < np.inf:
        raise ValueError("positive finite duration required")
    seed_delta = .001
    result = continuation(warm_K, divisions, fraction, (seed_delta,))
    index = result["corner_index"]
    target = result["target"] = dict(step_s=step_s)
    step = equations(divisions=divisions, consistent_fraction=fraction)
    # The isolated body has no heat input until the gap closes.
    detached = target["detached"] = dict(corner_K=300., area_m2=0., above_bath_K=0.)
    try:
        cold = dict(end_K=[300.]*(divisions+1)**3, step_s=step_s, consistent_fraction=fraction)
        detached["substitution_J"] = substitute(cold, divisions)
        if not detached["substitution_J"] < 1e-9:
            raise RuntimeError("detached balance failed")
        detached["end_K"] = cold["end_K"]
    except FAILURES as exc:
        detached["unresolved"] = str(exc)
    for label, sign in (("lower", -1), ("upper", 1)):
        path = target[label] = dict(attempts=[])
        try:
            if "turn" not in result:
                raise RuntimeError("no turn located")
            turn = result["turn"]
            if step_s <= turn["step_s"]:
                raise RuntimeError("duration not above local minimum")
            initial = result["pairs"][0][label]
            if "end_K" not in initial:
                raise RuntimeError("missing near-turn seed")
            seed = np.asarray(initial["end_K"])-300
            delta = seed_delta
            while True:
                delta *= 2
                dt = min(step_s, turn["step_s"]+delta)
                attempt = dict(step_s=dt)
                path["attempts"].append(attempt)
                seed = correct(step, dt, seed, index, sign, turn["corner_K"],
                               fraction, divisions, attempt)
                if dt == step_s:
                    path.update(attempt)
                    break
        except FAILURES as exc:
            path["unresolved"] = str(exc)
    if all("end_K" in target[key] for key in ("lower", "upper")):
        target["separation_K"] = target["upper"]["corner_K"]-target["lower"]["corner_K"]
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", type=int, nargs="+", default=[1, 2])
    parser.add_argument("--fraction", type=float, default=.5)
    parser.add_argument("--step-s", type=float, default=5.)
    parser.add_argument("--cycles", type=int, help="cold-warm pairs followed by a cold hold")
    parser.add_argument("--hold-s", type=float, default=.25)
    parser.add_argument("--subdivisions", type=int, nargs="+", default=[1, 4])
    args = parser.parse_args()
    warm = study()["trials"][2]
    for n in args.divisions:
        result = absolute(warm["end_K"], args.step_s, n, args.fraction) if "end_K" in warm else warm
        if args.cycles is not None and "target" in result:
            for key in ("detached", "lower", "upper"):
                branch = result["target"][key]
                if "end_K" in branch:
                    branch["switch"] = compare(branch["end_K"], args.fraction, args.subdivisions,
                                               divisions=n, cycles=args.cycles, hold_s=args.hold_s)
        print(json.dumps(result, allow_nan=False), flush=True)
