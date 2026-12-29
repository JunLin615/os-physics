"""Joint gap and bath corners on crossed finite-fixture meshes."""
import argparse
from itertools import product
import json
import math

if __package__:
    from .fixture_patch import sample_sign, summarize
else:
    from fixture_patch import sample_sign, summarize


def corners(gap_nm=17.23, gap_error_nm=.02, bath_K=299., bath_error_K=.02,
            layers=(1, 2), depth=1, local=True):
    """Hold the shoe quadrature fixed while doubling both in-plane counts."""
    gaps = gap_nm-gap_error_nm, gap_nm+gap_error_nm
    baths = bath_K-bath_error_K, bath_K+bath_error_K
    if not (0 <= gaps[0] < gap_nm < gaps[1] < math.inf and
            0 < baths[0] < bath_K < baths[1] < math.inf):
        raise ValueError("need distinct finite corners with nonnegative gap and positive bath")
    if (len(layers) != 2 or any(type(n) is not int for n in layers)
            or not 0 < layers[0] < layers[1] or type(depth) is not int or not 0 <= depth <= 4):
        raise ValueError("need two increasing positive layer counts and fine depth 0 to 4")
    rows = []
    for gap, bath in product(gaps, baths):
        samples = []
        for p, n in product((1, 2), layers):
            settings = dict(plane=p, layers=n, depth=depth+2-p)
            state = summarize(local, gap_nm=gap, bath_K=bath, **settings)
            if not all(math.isfinite(state[key]) for key in ("tilt_rad", "compression_N")):
                raise ArithmeticError("unresolved fixture observation")
            samples.append(dict(**settings, **state))

        def shifts(key):
            a, b, c, d = [s[key] for s in samples]
            return dict(plane=d-b, thickness=d-c, mixed=(d-b)-(c-a))

        rows.append(dict(gap_nm=gap, bath_K=bath, samples=samples,
                         delta_rad=shifts("tilt_rad"), delta_N=shifts("compression_N")))
    # Each corner ends with the doubly refined result.
    angles = [r["samples"][-1]["tilt_rad"] for r in rows]
    forces = [r["samples"][-1]["compression_N"] for r in rows]
    fine = dict(**sample_sign(angles), range_N=[min(forces), max(forces)],
                peak_absolute_tilt_index=max(range(4), key=lambda i: abs(angles[i])),
                peak_compression_index=forces.index(max(forces)))
    return dict(law="local" if local else "uniform", corners=rows, refined=fine)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gap-nm", type=float, default=17.23)
    parser.add_argument("--gap-error-nm", type=float, default=.02)
    parser.add_argument("--bath-K", type=float, default=299.)
    parser.add_argument("--bath-error-K", type=float, default=.02)
    parser.add_argument("--layers", type=int, nargs=2, default=[1, 2])
    parser.add_argument("--depth", type=int, default=1)
    parser.add_argument("--uniform", dest="local", action="store_false")
    print(json.dumps(corners(**vars(parser.parse_args())), allow_nan=False))
