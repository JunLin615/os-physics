"""Bound a gain-change box under post-calibration lag and cutoff drift."""
import argparse
from fractions import Fraction
from functools import lru_cache
from itertools import product
import json
import math

from .panel_cooling import pulse
from .panel_followup import direct_rise
from .panel_many import check
from .panel_switch_bins import relaxation


def study(fits, names, times, spans, off, *, jitter=0., lag=0., cap=.01,
          relative=.05, allowance=.00025, interior_s=()):
    """Hold calibration constant. Vary the next run's first-order lag and cutoff."""
    if (len(names) != 2 or names[0] == names[1] or len(spans) != 2
            or not times or not all(0 < t < math.inf for t in times)
            or not 0 <= jitter < off < math.inf or not 0 <= lag < math.inf
            or not all(0 <= a <= b <= off-jitter for a, b in spans)):
        raise ValueError("check models, times, jump spans and drift limits")
    interior_s = tuple(interior_s)
    cuts = {off-jitter, off+jitter}
    if not all(off-jitter < t < off+jitter for t in interior_s):
        raise ValueError("interior cutoffs must be strictly inside the jitter range")
    samples = sorted(cuts.union(interior_s))
    lookup = {f"model_{i}": row for i, row in enumerate(fits)}
    cases = []
    for name, span in zip(names, spans):
        fit = lookup[name]
        if "unresolved" in fit or not fit["joint"]["feasible"] or lag > fit["lag_s"]:
            raise ValueError("need calibrated models and nonnegative perturbed time constants")
        endpoints = {}
        for tau in sorted({fit["lag_s"]-lag, fit["lag_s"]+lag}):
            @lru_cache(None)
            def step(t):
                return direct_rise(dict(fit, lag_s=tau), t) if t > 0. else 0.

            for c in samples:
                endpoints[tau, c] = dict(bias_K=fit["joint"]["bias_K"],
                                         step_K=[step(t) for t in times],
                                         delayed_K=[[step(t-j) for t in times] for j in (*span, c)])
        cases.append(endpoints)

    def envelope(endpoints):
        # A larger time constant reduces a monotone step. Earlier cutoff
        # increases the subtracted step. Keep these two effects independent.
        slow, late = max(endpoints)
        fast, early = min(endpoints)
        low, high = endpoints[slow, late], endpoints[fast, early]
        return dict(low, upper_K=high)

    result = relaxation(*map(envelope, cases), 0, 0, 2, relative, allowance, cap=cap)

    def exact_pulse(table):
        # Calibration projections round outwards. Interior floats are
        # feasible offsets, whereas rounded endpoints need not be.
        lo, hi = table["bias_K"]
        inner = [math.nextafter(lo, hi), math.nextafter(hi, lo)]
        if inner[0] > inner[1]:
            return None
        converted = dict(table, bias_K=inner, step_K=list(map(Fraction, table["step_K"])),
                         delayed_K=[list(map(Fraction, row)) for row in table["delayed_K"]])
        return pulse(converted, 2, 2)

    checks, interior = [], []
    if not result.get("separated"):
        for (a, x), (b, y) in product(*(c.items() for c in cases)):
            left, right = exact_pulse(x), exact_pulse(y)
            for i, j in product(range(2), repeat=2):
                if left is None or right is None:
                    test = dict(unresolved="no interior floating offset")
                else:
                    test = check(left, right, i, j, relative, allowance)
                if "rational" in test:
                    gains = list(map(Fraction, test["rational"]["gains"]))
                    test["overlap_at_cap"] = max(abs(gains[0]-gains[1]),
                                                 abs(gains[2]-gains[3])) <= Fraction(cap)
                output = checks if a[1] in cuts and b[1] in cuts else interior
                output.append(dict(lag_s=[a[0], b[0]], off_s=[a[1], b[1]],
                                   jump_s=[spans[0][i], spans[1][j]], **test))

    def tables(selected):
        return [[dict(lag_s=tau, off_s=c, **table)
                 for (tau, c), table in case.items() if c in selected] for case in cases]

    report = dict(models=names, times_s=times, jump_s=spans, off_s=off,
                  jitter_s=jitter, lag_drift_s=lag, cap=cap, relative=relative,
                  allowance_K=allowance, endpoints=tables(cuts),
                  relaxation=result, endpoint_checks=checks)
    if interior_s:
        report.update(interior_s=sorted(set(interior_s)), interior_checks=interior,
                      interior_tables=tables(set(interior_s)))
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("file", help="one panel_mismatch record")
    p.add_argument("--models", nargs=2, default=["model_32", "model_35"])
    p.add_argument("--times", type=float, nargs="+", default=[.005, .01, .02, .052, .055, .1])
    p.add_argument("--spans", type=float, nargs=4, default=[.0125, .015, .0075, .01])
    p.add_argument("--off", type=float, default=.05)
    p.add_argument("--jitter", type=float, default=0.)
    p.add_argument("--lag", type=float, default=0.)
    p.add_argument("--interior", type=float, nargs="+", default=[],
                   help="additional absolute heater cutoff times in seconds, per hypothesis")
    p.add_argument("--cap", type=float, default=.01)
    args = p.parse_args()
    with open(args.file, encoding="utf8") as stream:
        cal = json.load(stream)
    report = study(cal["fits"], args.models, args.times, [args.spans[:2], args.spans[2:]],
                   args.off, jitter=args.jitter, lag=args.lag, cap=args.cap, interior_s=args.interior)
    print(json.dumps(report, allow_nan=False))
