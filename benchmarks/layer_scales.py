"""Weighted clamp stress under arbitrary bounded temperature perturbations."""
import json
from fractions import Fraction as Q
from math import isqrt

from os_physics.monitor_bracket import _round
from .layer_exact_work import study


def sensitivity(report):
    """Upper bound for one corner, including nonsymmetric thermal errors."""
    if not report["single"] or not report["heated"]:
        raise ValueError("a single-corner hot trial is required")
    # Each material occupies 1e-6 m³. I:C:I = 3E/(1-2nu).
    per_K2 = sum(Q(3*E*a*a, 10**16)/(1-2*nu)
                 for E, a, nu in [(70_000_000_000, 1, Q(23, 100)),
                                  (35_000_000_000, 2, Q(31, 100))])
    square = per_K2*Q(report["trial_lift_N_m"])/Q(report["effective_area_m2"])**2
    scale = 1 << 60
    return _round(Q(1+isqrt(int(square*scale**2)), scale))


def sweep(spans):
    common, local = [study(True, corner=True, spans=spans, single=s) for s in (False, True)]
    lo, hi = common["weighted_xx_Pa"]
    rate = sensitivity(local)
    margin = Q(rate)/100  # arbitrary +/-10 mK spatial disturbance
    return dict(spans_m=common["spans_m"], symmetric_Pa=[lo, hi],
                single_Pa=local["weighted_xx_Pa"], sensitivity_Pa_K=rate,
                perturbed_10mK_Pa=[_round(Q(lo)-margin, -1), _round(Q(hi)+margin)])


if __name__ == "__main__":
    for sizes in ((1, 1), (1, 2), (2, 2)):
        print(json.dumps(sweep(sizes), allow_nan=False), flush=True)
