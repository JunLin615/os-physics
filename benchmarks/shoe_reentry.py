"""Find delay pairs giving opposite signs of nodal maxima at warm pulse edges."""
import argparse
import json

import numpy as np

from .shoe_absolute import absolute
from .shoe_face import study
from .shoe_face_rates import integrate
from .shoe_tree import FAILURES


def reentry(initial_K, hold_s=.00096, delay_s=.00002, width_change_s=0., *,
            divisions=1, fraction=.5, method="DOP853", rtol=1e-9,
            depth=12, guard_K=1e-9, threshold_K=320.):
    """Refine adjacent sampled sign changes on either edge of the first pulse."""
    if (not 0 < 3*hold_s < np.inf or not -hold_s < width_change_s < hold_s
            or not 0 < delay_s < hold_s-width_change_s/2
            or not 0 <= guard_K < np.inf or not 0 < threshold_K < np.inf
            or method not in ("Radau", "DOP853") or type(depth) is not int or depth < 0):
        raise ValueError("invalid pulse, threshold, depth or integrator")
    samples = {}

    def sample(delay):
        start = hold_s+delay-width_change_s/2
        stop = 2*hold_s+delay+width_change_s/2
        holds = []
        row = samples[delay] = dict(delay_s=delay, edges_s=[start, stop], holds=holds)
        try:
            integrate(initial_K, rtol, method=method, divisions=divisions,
                      consistent_fraction=fraction, hold_s=[start, stop-start],
                      max_step_s=hold_s/8, baths_K=(290., 320.), completed=holds.append)
        except FAILURES as exc:
            row["unresolved"] = str(exc)
        for h in holds:
            diff = max(h["end_K"])-threshold_K
            h.update(excess_K=diff, sign=1 if diff > guard_K else -1 if diff < -guard_K else 0)

    def intervals():
        points = sorted(samples)
        for a, b in zip(points, points[1:]):
            for edge, (left, right) in enumerate(zip(samples[a]["holds"], samples[b]["holds"])):
                if left["sign"]*right["sign"] < 0:
                    yield dict(edge=edge, delays_s=[a, b])

    for d in (-delay_s, 0., delay_s):
        sample(d)
    for _ in range(depth):
        mids = set()
        for pair in intervals():
            a, b = pair["delays_s"]
            mid = a+(b-a)/2
            if a < mid < b:
                mids.add(mid)
        if not mids:
            break
        for mid in sorted(mids):
            sample(mid)
    initially_hot = bool(np.max(initial_K)-threshold_K > guard_K)
    return dict(initially_hot=initially_hot, samples=[samples[d] for d in sorted(samples)],
                opposite_signs=list(intervals()),
                reentry_delays_s=sorted(d for d, row in samples.items()
                                        if initially_hot and
                                        [h["sign"] for h in row["holds"]] == [-1, 1]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hold-s", type=float, default=.00096)
    parser.add_argument("--delay-s", type=float, default=.00002)
    parser.add_argument("--width-change-s", type=float, default=0.)
    parser.add_argument("--method", choices=["DOP853", "Radau"], default="DOP853")
    parser.add_argument("--divisions", type=int, default=1)
    parser.add_argument("--fraction", type=float, default=.5)
    parser.add_argument("--rtol", type=float, default=1e-9)
    parser.add_argument("--depth", type=int, default=12)
    parser.add_argument("--threshold-K", type=float, default=320.)
    parser.add_argument("--guard-K", type=float, default=1e-9)
    args = parser.parse_args()
    seed = study()["trials"][2]
    result = dict(settings=vars(args), seed=seed, branches={})
    if "end_K" in seed:
        target = absolute(seed["end_K"], divisions=args.divisions, fraction=args.fraction)["target"]
        result["target"] = target
        for name in ("detached", "lower", "upper"):
            if "end_K" in target[name]:
                result["branches"][name] = reentry(target[name]["end_K"], **vars(args))
    print(json.dumps(result, allow_nan=False))
