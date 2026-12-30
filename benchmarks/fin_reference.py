"""Reprice disjoint fin_memory certificates with one drifting reference per run."""
import argparse
from fractions import Fraction as F
import json
import math
from pathlib import Path

from .fin_memory import M, RHO, C, downward, drift_cost


def seconds(support, distance, alpha, low, high, mismatch, reach, shared=False):
    """Upper cost per unit reference slew, in near units before gain."""
    samples = [r for r in support if "run" in r]
    mass = sum((abs(F(r["price"])) for r in samples), F(0))
    lost = F(-math.expm1(-distance*math.sqrt(high/alpha)))
    # Split 1 - step response into a constant and a transient. The latter
    # has integral bounded by the unit-source residence time.
    nominal = drift_cost(samples)["shared_lipschitz" if shared else "separate_lipschitz"]
    joint = lost*(nominal+mass*F(reach)) + mass*(lost/F(low)+F(mismatch))
    separate = sum((abs(F(r["price"]))*(F(r["time_s"])+F(reach)+F(mismatch))
                    for r in samples), F(0))
    return min(joint, separate)


def study(data, rate, difference_K=None):
    """Use the original signed supports without changing which far rows are omitted."""
    if not math.isfinite(rate) or rate < 0 or data.get("reference_K_s"):
        raise ValueError("give a finite nonnegative rate and an unpriced reference")
    if not data.get("kernel_skew"):
        raise ValueError("require kernel skew for time support")
    if difference_K is not None and not 0 <= difference_K < math.inf:
        raise ValueError("finite nonnegative difference required")
    reach = data.get("reach_s", data["skew_s"])
    alpha = data["k_W_mK"]/(RHO*C)
    low, high = [alpha*M*M*h for h in data["loss"]]
    far = F(data.get("far_drift_K_s", 0.))
    best = None
    for i, row in enumerate(data["rows"]):
        checks = [row["dual"], *row.get("additional_checks", [])]
        if len(checks) != data.get("far_outliers", 0)+1:
            return dict(lower_K=0., incomplete_cell=i)
        for j, check in enumerate(checks):
            s = check["support"]
            distance = row["effective_mm"][1]/1000
            params = (s, distance, alpha, low, high, data["mismatch_s"], reach)
            cost = F(rate)*seconds(*params)
            if difference_K is not None:
                # Replace either run by the other's drift in the constant
                # part only. Both retain their own transient and clock costs.
                lost = F(-math.expm1(-distance*math.sqrt(high/alpha)))
                smaller = min(sum((abs(F(r["price"])) for r in s if r.get("run") == run), F(0))
                              for run in (1, 2))
                cost = min(cost, F(rate)*seconds(*params, shared=True)
                           + lost*smaller*F(difference_K))
            debit = F(1.05)*cost
            lower = F(check["exact_K"])-debit-far*drift_cost(s)["separate_lipschitz"]
            if best is None or lower < best[0]:
                best = lower, i, j, debit
    lower, i, j, debit = best
    return dict(lower_K=downward(max(F(0), lower)), cell=i, check=j,
                reference_cost_K=float(debit), reference_K_s=rate, reach_s=reach, difference_K=difference_K)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("record", type=Path)
    parser.add_argument("--rate", type=float, required=True)
    parser.add_argument("--difference-K", type=float)
    args = parser.parse_args()
    print(json.dumps(study(json.loads(args.record.read_text()), args.rate, args.difference_K), allow_nan=False))
