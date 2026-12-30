"""Select two readings with one unknown heater scale and one common offset."""
import argparse
from fractions import Fraction
from itertools import combinations
import json

from os_physics.panel_partition import solve, _range
from .panel_excitation import design, direct
from .panel_volume import model, step


def separation(a, b, bias_a, bias_b, relative, allowance, *, fixed_second=False):
    """Signed support gap in K, normalized by the 1-norm of the normal."""
    if not (0 <= relative <= 1 and 0 <= allowance < float("inf")):
        raise ValueError("check gain uncertainty and reading allowance")
    x, y, l, r = [tuple(map(Fraction, pair)) for pair in (a, b, bias_a, bias_b)]
    if any(len(v) != 2 for v in (x, y, l, r)) or l[0] > l[1] or r[0] > r[1]:
        raise ValueError("give two readings and ordered bias ranges")
    # Difference of two parallelograms plus two readout boxes. Its edges
    # are parallel to x, y, the common offset and the coordinate axes.
    def project(v, d):
        return sum(i*j for i, j in zip(v, d))
    def gaps():
        for u, v in (x, y, (1, 1), (1, 0), (0, 1)):
            scale = Fraction(abs(u)+abs(v))
            if not scale:
                continue
            for sign in (-1, 1):
                d = (sign*v/scale, -sign*u/scale)
                p, q = project(x, d), project(y, d)
                offset = min(sum(d)*(i-j) for i in l for j in r)
                error = Fraction(relative)*abs(p)+Fraction(allowance)
                if not fixed_second:
                    error += Fraction(relative)*abs(q)+Fraction(allowance)
                yield p-q+offset-error, d
    gap, normal = max(gaps())
    return dict(gap_K=_range([gap]), separated=gap > 0, normal=list(map(float, normal)))


def study(seconds, watts=.1, relative=.05, allowance=.00025, nz=16):
    if len(set(seconds)) < 2 or len(set(seconds)) != len(seconds):
        raise ValueError("use at least two distinct times")
    data, rows = design(sorted(seconds), watts, relative, allowance, nz=nz)
    fits = solve(**data)["models"]
    bias = {k: v["bias_K"] for k, v in fits.items() if v["feasible"]}
    proposals = []
    for p, q in combinations(rows, 2):
        rises = {k: [p["rise_K"][k], q["rise_K"][k]] for k in bias}
        pairs = [dict(models=[i, j], **separation(rises[i], rises[j], bias[i], bias[j],
                                                 relative, allowance))
                 for i, j in combinations(bias, 2)]
        proposals.append(dict(times_s=[p["time_s"], q["time_s"]], rises_K=rises,
                              comparisons=pairs, worst_gap_K=min(r["gap_K"][0] for r in pairs)))
    best = max(proposals, key=lambda p: p["worst_gap_K"])
    def build(a, b):
        f = model(16, 40, 16, bead=a, rejected=b, depth_contrast=.5)
        return lambda time: step(f, time)
    measured = [direct(build, t, watts) for t in best["times_s"]]
    checks = {}
    for k, values in best["rises_K"].items():
        # A fixed observation has neither uncertain gain nor offset.
        # The box of width allowance is applied once, on the prediction.
        checks[k] = separation(values, measured, bias[k], [0., 0.], relative, allowance,
                               fixed_second=True)
    return dict(watts=watts, relative=relative, allowance_K=allowance, nz=nz, bias_K=bias,
                candidates=proposals, selected_s=best["times_s"], reference_K=measured,
                checked=checks)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--times", type=float, nargs="+", default=[.001, .005, .02, .05, .1, .2])
    parser.add_argument("--relative", type=float, default=.05)
    parser.add_argument("--nz", type=int, default=16)
    args = parser.parse_args()
    print(json.dumps(study(args.times, relative=args.relative, nz=args.nz), allow_nan=False))
