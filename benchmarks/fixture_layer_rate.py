"""Test contraction of successive thermal-layer contrasts at a common exposure."""
import argparse
from fractions import Fraction
import json
from math import isfinite

from .fixture_layer_plane import _subtract
from .fixture_layer_split import _effect, _sweeps


def _scale(trace, factor):
    return [dict(r, tilt_nrad=factor*r["tilt_nrad"], tilt_rate_nrad_s=factor*r["tilt_rate_nrad_s"])
            for r in trace]


def study(first, second, gate, factor=.5, error_nrad=0.):
    if not isfinite(factor) or factor <= 0:
        raise ValueError("positive finite contraction factor required")
    if second["substeps"] != 2*first["substeps"] or any(
            first.get(k, 0.) != second.get(k, 0.) for k in
            ("counts", "depth", "transfer_J", "mass", "stations_m", "alpha_per_s", "beta_s")):
        raise ValueError("double only the pulse step count")
    initial, x = _sweeps([first], error_nrad)
    final, y = _sweeps([second], error_nrad)
    if not x or not y:
        return dict(unresolved=[initial.get("unresolved"), final.get("unresolved")])
    for key in ("rows", "angle_traces"):
        if any(first[key][a] != second[key][b] for a, b in (("time", "base"), ("both", "space"))):
            raise ValueError("shared middle history differs")
    levels = [x[0], x[1], y[1]]
    a, b, c = [_subtract(high, low) for _, (low, high) in levels]

    def change(u, v):
        return _effect(dict(base=u, space=v), "space_at_coarse_time", gate, error_nrad)

    def balance(s):
        # (c-b) + s*(b-a), evaluated at the same opening and closing times.
        return _effect(dict(both=c, space=b, time=_scale(a, s), base=_scale(b, s)),
                       "interaction", gate, error_nrad)

    plus, minus = balance(Fraction(factor)), balance(-Fraction(factor))
    signs = plus["sign"], minus["sign"]
    decision = "unresolved" if None in signs else "below" if signs[0] != signs[1] else "above"
    return dict(counts=first["counts"], total_steps=[steps for steps, _ in levels],
                factor=factor, error_nrad=error_nrad, first_change=change(a, b),
                second_change=change(b, c), plus=plus, minus=minus, magnitude=decision)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("files", nargs=2, type=argparse.FileType())
    p.add_argument("--gate", nargs=4, type=float, default=[4.9e-7, 5.1e-7, 9.9e-7, 1.01e-6])
    p.add_argument("--factor", type=float, default=.5)
    p.add_argument("--error-nrad", type=float, default=1e-10)
    args = p.parse_args()
    print(json.dumps(study(*map(json.load, args.files), args.gate, args.factor, args.error_nrad),
                     allow_nan=False))
