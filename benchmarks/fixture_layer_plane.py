"""Cross thermal thickness with independent in-plane meshes at fixed front depth."""
import argparse
from fractions import Fraction
import json

from .fixture_layer_split import _effect, _sweeps


def _subtract(a, b):
    """Keep exact differences of represented numbers at verified common knots."""
    return [dict(time_s=x["time_s"],
                 tilt_nrad=Fraction(x["tilt_nrad"])-Fraction(y["tilt_nrad"]),
                 tilt_rate_nrad_s=Fraction(x["tilt_rate_nrad_s"])-Fraction(y["tilt_rate_nrad_s"]))
            for x, y in zip(a, b, strict=True)]


def compare(runs, first_s, last_s, short_s, long_s, *, error_nrad=0.):
    if len(runs) != 4:
        raise ValueError("require four thermal-layer sweeps")
    p, t, q, m = runs[0]["counts"]
    expected = [[p, t, q, m], [2*p, t, q, m], [p, t, 2*q, m], [2*p, t, 2*q, m]]
    if [list(run["counts"]) for run in runs] != expected:
        raise ValueError("require original, thermal, mechanical and joint plane meshes")
    out, levels = _sweeps(runs, error_nrad)
    gate = (first_s, last_s, short_s, long_s)

    def difference(a, b):
        return _effect(dict(base=a, space=b), "space_at_coarse_time", gate, error_nrad)

    def planes(a, b, c, d):
        mix = _effect(dict(base=a, space=b, time=c, both=d), "interaction", gate, error_nrad)
        return dict(thermal=difference(a, b), mechanical=difference(a, c),
                    joint=difference(a, d), interaction=mix)

    for steps, traces in levels:
        low, high = traces[::2], traces[1::2]
        delta = [_subtract(b, a) for a, b in zip(low, high)]
        layers = {name: difference(a, b) for name, a, b in
                  zip(("original", "thermal", "mechanical", "joint"), low, high)}
        out["levels"].append(dict(total_steps=steps, layer_contrast=layers,
                                  planes_original=planes(*low), planes_doubled=planes(*high),
                                  planes_on_layer_contrast=planes(*delta)))
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs=4)
    for name in ("first_s", "last_s", "short_s", "long_s"):
        parser.add_argument(name, type=float)
    parser.add_argument("--error-nrad", type=float, default=0.)
    args = vars(parser.parse_args())
    runs = []
    for path in args.pop("files"):
        with open(path, encoding="utf8") as stream:
            runs.append(json.load(stream))
    print(json.dumps(compare(runs, **args), allow_nan=False))
