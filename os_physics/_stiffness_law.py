"""Reversible temperature scaling of the complete elastic tensor."""
from functools import lru_cache

import numpy as np


def law(params):
    if "stiffness_law" not in params:
        return None
    spec = params.pop("stiffness_law")
    if not isinstance(spec, dict) or set(spec) != {"slope_per_K", "range_delta_K"}:
        raise ValueError("stiffness_law needs slope_per_K and range_delta_K")
    b, limits = spec["slope_per_K"], spec["range_delta_K"]
    if (not isinstance(limits, (list, tuple)) or len(limits) != 2
            or any(type(v) not in (int, float) or not np.isfinite(v) for v in [b, *limits])
            or not limits[0] <= 0 <= limits[1] or limits[0] == limits[1]):
        raise ValueError("stiffness_law needs finite slope and increasing range including zero")
    scale = 1+b*np.asarray(limits, float)
    if not np.isfinite(scale).all() or np.min(scale) <= 0:
        raise ValueError("stiffness_law must remain positive throughout range_delta_K")
    return b, *limits


@lru_cache(maxsize=1)
def volume_rule():
    # Duffy product. The map's two nonconstant Jacobian factors enter
    # the Jacobi weights. Each remaining variable has degree at most four.
    from scipy.special import roots_jacobi
    rules = []
    for exponent in (2, 1, 0):
        points, weights = roots_jacobi(3, exponent, 0)
        rules.append(list(zip((points+1)/2, weights/weights.sum())))
    return [(np.array([u, (1-u)*v, (1-u)*(1-v)*w, (1-u)*(1-v)*(1-w)]), a*b*c)
            for u, a in rules[0] for v, b in rules[1] for w, c in rules[2]]


def integrate(B, gradient, D, d, expansion, alpha_law, slope, volume):
    from .solid import _quadratic_B
    if np.any(d < slope[1]) or np.any(d > slope[2]) or not np.isfinite(d).all():
        raise ValueError("delta_K outside stiffness_law range")
    block = np.zeros((B.shape[1], B.shape[1]))
    force = np.zeros(B.shape[1])
    for q, weight in volume_rule():
        op = _quadratic_B(gradient, q) if gradient is not None else B
        change = q @ d
        thermal = change*expansion
        if alpha_law is not None:
            thermal += .5*change**2*alpha_law[0]
        term = volume*weight*(1+slope[0]*change)*op.T @ D
        block += term @ op
        force += term @ thermal
    return block, force.reshape(-1, 3)
