"""Resolve a signed tilt threshold in top temperature on independent Q2 grids."""
import argparse
import json
import math

from scipy.optimize import brentq

from .fixture_hex import Fixture


def crossing(fixture, limit_nrad, bounds_K, *, gap_nm=17.21, bath_K=299.02, order=12, start_nm=None):
    lo, hi = bounds_K
    if not (0 < lo < hi < math.inf and math.isfinite(limit_nrad)):
        raise ValueError("ordered positive temperatures and a finite signed limit required")
    samples = []
    row = dict(limit_nrad=limit_nrad, gap_nm=gap_nm, bath_K=bath_K, curve_order=order,
               start_nm=start_nm, samples=samples)

    def residual(top):
        r = fixture.solve(gap_nm=gap_nm, bath_K=bath_K, top_K=top, curve_order=order, start_nm=start_nm)
        tilt = r["tilt_rad"]*1e9
        samples.append(dict(top_K=top, tilt_nrad=tilt, mismatch_nm=r["mismatch_nm"]))
        return tilt-limit_nrad

    try:
        left, right = residual(lo), residual(hi)
        if left*right > 0:
            return dict(row, unresolved="no sign bracket")
        top = brentq(residual, lo, hi, xtol=1e-9)
        if abs(residual(top)) > 1e-5:
            return dict(row, unresolved="tilt residual or branch jump")
        return dict(row, crossing_K=top)
    except ArithmeticError as exc:
        return dict(row, unresolved=str(exc))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit-nrad", type=float, default=20.)
    parser.add_argument("--bounds-K", nargs=2, type=float, default=[300.098, 300.102])
    parser.add_argument("--planes", nargs="+", type=int, default=[1, 2, 3])
    parser.add_argument("--layers", type=int, default=4)
    args = parser.parse_args()
    for p in args.planes:
        f = Fixture(p, args.layers, 12)
        rows = [crossing(f, args.limit_nrad, args.bounds_K, order=order, start_nm=start)
                for order, start in [(None, None), (12, None), (12, -40.)]]
        print(json.dumps(dict(plane=p, layers=args.layers, trials=rows)), flush=True)
