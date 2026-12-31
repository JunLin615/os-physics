"""Reversible temperature dependence of the complete elastic tensor."""
from functools import lru_cache

import numpy as np


def law(params):
    if "stiffness_law" not in params:
        return None
    spec = params.pop("stiffness_law")
    if not isinstance(spec, dict) or "range_delta_K" not in spec:
        raise ValueError("stiffness_law needs a slope and range_delta_K")
    limits = spec["range_delta_K"]
    if (not isinstance(limits, (list, tuple)) or len(limits) != 2
            or any(type(v) not in (int, float) or not np.isfinite(v) for v in limits)
            or not limits[0] <= 0 <= limits[1] or limits[0] == limits[1]):
        raise ValueError("stiffness_law needs finite increasing range including zero")
    from .solid import _constitutive
    base = _constitutive(params.get("E_Pa"), params.get("nu"), params.get("elasticity"))
    if set(spec) == {"slope_per_K", "range_delta_K"}:
        b = spec["slope_per_K"]
        if type(b) not in (float, int) or not np.isfinite(b):
            raise ValueError("stiffness_law requires finite slope_per_K")
        if min(1+b*d for d in limits) <= 0:
            raise ValueError("stiffness_law must remain positive throughout range_delta_K")
        slope = b*base
    elif set(spec)-{"axes", "rotvec_rad"} == {"slope_Pa_K", "range_delta_K"}:
        from ._axes import material_axes
        from ._elastic import rotate_matrix
        slope = np.asarray(spec["slope_Pa_K"], float)
        if (slope.shape != (6, 6) or not np.isfinite(slope).all()
                or not np.allclose(slope, slope.T, atol=0, rtol=1e-12)):
            raise ValueError("stiffness_law slope_Pa_K must be finite symmetric 6x6")
        slope = .5*slope+.5*slope.T
        if "axes" in spec:
            slope = rotate_matrix(slope, material_axes(spec, "stiffness_law"))
        elif "rotvec_rad" in spec:
            raise ValueError("stiffness_law needs explicit axes with rotvec_rad")
    else:
        raise ValueError("stiffness_law needs either slope_per_K or slope_Pa_K")
    # Affine interpolation preserves positive definiteness between endpoints.
    for change in limits:
        end = base+change*slope
        if not np.isfinite(end).all() or np.linalg.eigvalsh(end)[0] <= 0:
            raise ValueError("stiffness_law must remain positive definite throughout range_delta_K")
    return slope, *limits


@lru_cache(maxsize=8)
def volume_rule(order=3):
    # Duffy product. The map's two nonconstant Jacobian factors enter
    # the Jacobi weights. Each variable integrates through degree 2*order-1.
    from scipy.special import roots_jacobi
    rules = []
    for exponent in (2, 1, 0):
        points, weights = roots_jacobi(order, exponent, 0)
        rules.append(list(zip((points+1)/2, weights/weights.sum())))
    return [(np.array([u, (1-u)*v, (1-u)*(1-v)*w, (1-u)*(1-v)*(1-w)]), a*b*c)
            for u, a in rules[0] for v, b in rules[1] for w, c in rules[2]]


def integrate(B, gradient, D, d, expansion, alpha_law, slope, volume):
    from .solid import _quadratic_B
    block = np.zeros((B.shape[1], B.shape[1]))
    force = np.zeros(B.shape[1])
    rule = volume_rule()
    # Evaluate the P2 shape derivatives together. Keep the original
    # accumulation order for the stiffness and thermal force.
    ops = (_quadratic_B(gradient, np.array([q for q, _ in rule]))
           if gradient is not None else [B]*len(rule))
    for (q, weight), op in zip(rule, ops):
        change = q @ d
        thermal = change*expansion
        if alpha_law is not None:
            thermal += .5*change**2*alpha_law[0]
        term = volume*weight*op.T @ (D+slope[0]*change)
        block += term @ op
        force += term @ thermal
    return block, force.reshape(-1, 3)
