"""Bound clock error with tiled compliance and a residual for the causal readout."""
import argparse
from fractions import Fraction as Q
import json

from .base_probe_continuum_clock import change, norm, pulse, sqrt_up
from .base_probe_tiles import solve


def lag_bound(pieces, tau, divisions):
    """Bound L1 of the zero-state lag for contiguous affine pieces with jumps."""
    if tau <= 0 or type(divisions) is not int or divisions < 1:
        raise ValueError("positive lag and subdivision count required")
    tau = Q(tau)
    scale = 10**15
    y = (Q(0), Q(0))
    area = residual = Q(0)
    for duration, start, end in pieces:
        if duration <= 0:
            raise ValueError("positive duration required")
        h = Q(duration)/divisions
        start, end = tuple(map(Q, start)), tuple(map(Q, end))
        x = start
        step = tuple((b-a)/Q(divisions) for a, b in zip(start, end, strict=True))
        for _ in range(divisions):
            z = tuple(a+d for a, d in zip(x, step, strict=True))
            # Rounded trapezoidal proposal. Charge the actual ODE defect.
            v = tuple(Q(round(scale*((2*tau-h)*u+h*(a+b))/(2*tau+h)), scale)
                      for u, a, b in zip(y, x, z, strict=True))
            area += h*(norm(y)+norm(v))/2
            slope = tuple(tau*(b-a)/h for a, b in zip(y, v))
            for state, drive in ((y, x), (v, z)):
                residual += h*norm([d+u-a for d, u, a in zip(slope, state, drive)])/2
            y, x = v, z
    # Continue the proposal exactly with free exponential decay.
    return area+tau*norm(y)+residual, residual


def study(tiles=2, count=7, endpoint=Q(1, 2000000), divisions=32):
    endpoint = Q(endpoint)
    tau = Q(1, 200)
    upper = Q(solve(tiles, count)["upper_m_N"])
    factor = sqrt_up(Q(12, 5)*upper)
    knots = [Q(i, 1000) for i in (0, 7, 11, 20, 40)]
    derivative = []
    for a, b in zip(knots, knots[1:]):
        slope = tuple((v-u)/(b-a) for u, v in zip(pulse(a), pulse(b)))
        derivative.append((b-a, slope, slope))
    variation, defect = lag_bound(derivative, tau, divisions)
    rows = []
    for width in (Q(7, 1000), Q(21, 1000)):
        common, opposite = change(width, endpoint)
        cuts = sorted(set(knots+[t-width for t in knots]))
        shifts = [tuple(v-u for u, v in zip(pulse(t), pulse(t+width))) for t in cuts]
        pieces = [(b-a, u, v) for a, b, u, v in zip(cuts, cuts[1:], shifts, shifts[1:])]
        area, residual = lag_bound(pieces, tau, divisions)
        tv = min(2*opposite, variation)
        same = min(common, tv, (area+2*endpoint*tv)/(width-2*endpoint))
        bound = endpoint*factor*max(same, tv/2)
        rows.append(dict(width_s=str(width), common_m_s2=str(same), opposite_m_s2=str(tv/2),
                         difference_defect_m_s=str(residual), bound_m=str(bound),
                         approximate_nm=float(bound*10**9)))
    return dict(tiles=tiles, count=count, endpoint_s=str(endpoint), tau_s=str(tau),
                divisions=divisions, compliance_m_N=str(upper),
                derivative_defect_m_s2=str(defect), rows=rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--tiles", type=int, default=2)
    p.add_argument("--count", type=int, default=7)
    p.add_argument("--divisions", type=int, default=32)
    p.add_argument("--endpoint", type=Q, default=Q(1, 2000000))
    print(json.dumps(study(**vars(p.parse_args())), allow_nan=False))
