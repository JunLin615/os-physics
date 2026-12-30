"""Constrain a two-path thermometer from an independent, uniform temperature step."""
import argparse
import json
import math

from mpmath.ctx_iv import MPIntervalContext


def _bounds(x):
    """Enlarge the floating presentation of each high-precision endpoint."""
    return [math.nextafter(float(x.a), -math.inf), math.nextafter(float(x.b), math.inf)]


def infer(samples_K, period_s, error_K):
    """Necessary intervals under a positive step, exact trigger and common gain."""
    if (len(samples_K) < 5 or not 0 < period_s < math.inf or not 0 <= error_K < math.inf
            or not all(map(math.isfinite, samples_K))):
        raise ValueError("need at least five finite samples, positive period and nonnegative error")
    iv = MPIntervalContext()
    iv.dps = 45
    noise = iv.mpf([-error_K, error_K])
    data = [iv.mpf(t)+noise for t in samples_K]
    differences = [v-u for u, v in zip(data, data[1:])]
    a, b, c, d = differences[:4]
    determinant = a*c-b*b
    result = dict(determinant_K2=_bounds(determinant))
    if any(t.b <= 0 for t in differences) or determinant.b < 0:
        return dict(result, incompatible="need increasing response and nonnegative determinant")
    if determinant.a <= 0:
        return dict(result, unresolved="cannot separate two active paths")
    # d[n+2] = S*d[n+1] - P*d[n]. S and P are pole sum and product.
    s = (a*d-b*c)/determinant
    p = (b*d-c*c)/determinant
    discriminant = s*s-4*p
    if discriminant.b <= 0:
        return dict(result, incompatible="positive determinant requires distinct real poles")
    if discriminant.a <= 0:
        return dict(result, unresolved="pole intervals not separated")
    root = iv.sqrt(discriminant)
    x, y = (s-root)/2, (s+root)/2
    if x.b <= 0 or y.a >= 1:
        return dict(result, incompatible="poles outside the open unit interval")
    if x.a <= 0 or y.b >= 1:
        return dict(result, unresolved="pole uncertainty reaches zero or one")
    # Recover the *undifferenced* step amplitudes before normalizing.
    fast = (a*y-b)/(1-x)
    slow = (b-a*x)/(1-y)
    if fast.b <= 0 or slow.b <= 0:
        return dict(result, incompatible="need two positive amplitudes")
    if fast.a <= 0 or slow.a <= 0:
        return dict(result, unresolved="amplitude uncertainty reaches zero")
    weight = 1/(1+slow/fast)
    first, second = (-period_s/iv.log(z) for z in (x, y))
    result.update(fast_s=_bounds(first), slow_s=_bounds(second),
                  fast_weight=_bounds(weight), spread_s=_bounds((second-first)/2))
    # Later samples do not enter the pole recovery. Test the recurrence locally.
    residuals = [differences[i]-s*differences[i-1]+p*differences[i-2]
                 for i in range(4, len(differences))]
    result["holdout_residuals_K"] = list(map(_bounds, residuals))
    if any(r.a > 0 or r.b < 0 for r in residuals):
        result["incompatible"] = "later sample violates step recurrence"
    return result


def synthetic(fast_s=.0025, slow_s=.0045, fast_weight=.75, period_s=.003, error_K=1e-8):
    """Cold equilibrium, instantaneous +1 K step at t=0, additive readout offset."""
    if not (0 < fast_s <= slow_s < math.inf and 0 <= fast_weight <= 1
            and 0 < period_s < math.inf):
        raise ValueError("check time constants, fast fraction and period")
    samples = [301-fast_weight*math.exp(-i*period_s/fast_s)
               -(1-fast_weight)*math.exp(-i*period_s/slow_s) for i in range(7)]
    return dict(samples_K=samples, period_s=period_s, error_K=error_K)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--file", help="JSON with samples_K, period_s and error_K")
    parser.add_argument("--error-K", type=float, nargs="+", help="synthetic sample error radii")
    args = parser.parse_args()
    if args.file and args.error_K:
        parser.error("use the error in the file for external inputs")
    if args.file:
        with open(args.file, encoding="utf8") as source:
            records = [json.load(source)]
    else:
        records = [synthetic(error_K=e) for e in args.error_K or [1e-8, 1e-6, 1e-4]]
    for record in records:
        print(json.dumps(dict(input=record, bounds=infer(**record)), allow_nan=False))
