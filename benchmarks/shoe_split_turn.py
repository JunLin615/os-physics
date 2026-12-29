"""Continue both warm implicit states down to short distances above a local turn."""
import argparse
import json

import numpy as np
from scipy.optimize import root

from .shoe_turn import locate, study, substitute
from .shoe_face import equations
from .shoe_tree import FAILURES


def correct(step, dt, seed, index, sign, corner, fraction, divisions, branch):
    """Retain a candidate even if a residual or branch check rejects it."""
    trial = root(lambda x: step(x, dt)[0], seed, tol=1e-11)
    rise = trial.x
    residual, _, area = step(rise, dt)
    branch.update(candidate_K=(300+rise).tolist(), corner_K=float(300+rise[index]),
                  residual_J=float(max(abs(residual))), area_m2=area,
                  above_bath_K=float(max(0., max(rise)-20.)))
    if not trial.success or not branch["residual_J"] < 1e-9:
        raise RuntimeError(trial.message if not trial.success else "large residual")
    if not np.all(rise > -300) or not sign*(branch["corner_K"]-corner) > 0:
        raise RuntimeError("nonphysical or wrong side of turn")
    check = dict(step_s=dt, consistent_fraction=fraction, end_K=branch["candidate_K"])
    branch["substitution_J"] = substitute(check, divisions)
    if not branch["substitution_J"] < 1e-9:
        raise RuntimeError("substituted balance failed")
    branch["end_K"] = branch.pop("candidate_K")
    return rise


def continuation(warm_K, divisions=1, fraction=.5, excess_s=(.01, .001, .0001, .00001)):
    excess = np.asarray(excess_s, float)
    if (excess.ndim != 1 or not len(excess) or not np.all(np.isfinite(excess) & (excess > 0))
            or not np.all(np.diff(excess) < 0)):
        raise ValueError("need decreasing positive duration increments")
    if fraction is None:
        raise ValueError("a fixed capacity fraction is required")
    result = locate(warm_K, divisions, fraction)
    if "turn" not in result:
        return result
    index = result["corner_index"]
    turn = result["turn"]
    corner = turn["corner_K"]
    step = equations(divisions=divisions, consistent_fraction=fraction)
    rows = result["pairs"] = []
    seeds = {}
    for delta in excess:
        dt = turn["step_s"]+float(delta)
        row = dict(excess_s=float(delta), step_s=dt)
        rows.append(row)
        for label, sign in (("lower", -1), ("upper", 1)):
            branch = row[label] = {}
            try:
                if label not in seeds:
                    choices = [r for r in result["trials"] if "end_K" in r and
                               sign*(r["corner_K"]-corner) > 0 and r["step_s"] >= dt]
                    if not choices:
                        raise RuntimeError("no outer seed at this duration")
                    seeds[label] = np.asarray(min(choices, key=lambda r: r["step_s"])["end_K"])-300
                seeds[label] = correct(step, dt, seeds[label], index, sign, corner,
                                       fraction, divisions, branch)
            except FAILURES as exc:
                branch["unresolved"] = str(exc)
        if all("end_K" in row[key] for key in ("lower", "upper")):
            gap = row["upper"]["corner_K"]-row["lower"]["corner_K"]
            row.update(separation_K=gap, separation_K_per_sqrt_s=float(gap/np.sqrt(delta)))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", type=int, default=1)
    parser.add_argument("--fraction", type=float, default=.5)
    parser.add_argument("--excess-s", type=float, nargs="+", default=argparse.SUPPRESS)
    trial = study()["trials"][2]
    result = continuation(trial["end_K"], **vars(parser.parse_args())) if "end_K" in trial else trial
    print(json.dumps(result, allow_nan=False))
