"""Continuum impulse ranges for a square-section elastic guide with a unilateral stop."""
from dataclasses import replace
from itertools import product
from math import hypot, isfinite

import numpy as np

from ._guide_ritz import Model
from ._guide_stress import snapshot, space, trials


def _switch(d, beta, W):
    """Bound mean complementary products over every convex combination of histories."""
    m = .5-beta/6
    cross = 1/6-beta**2/30
    # For each vertex form q/k and slack at both ends. For fixed weights,
    # the time-mean product is a quadratic form in the common weights.
    positive, slack = np.maximum(d, 0.), np.maximum(-d, 0.)
    def pair(a, b):
        return np.einsum("itk,jtk->tij", a, b)*W**2/d.shape[-1]

    weights = [(1-m-cross)[:, None, None], cross[:, None, None], (m-cross)[:, None, None]]
    rows = pair(positive[:, :-1], slack[:, :-1])*weights[0]
    rows += (pair(positive[:, :-1], slack[:, 1:])+pair(positive[:, 1:], slack[:, :-1]))*weights[1]
    rows += pair(positive[:, 1:], slack[:, 1:])*weights[2]
    symmetric = .5*(rows+rows.transpose(0, 2, 1))
    # At least 1/n of the product weights occur on the diagonal.
    diag = symmetric.diagonal(axis1=1, axis2=2).max(axis=1)
    return diag+(1-1/len(d))*(symmetric.max(axis=(1, 2))-diag)


def _number(value):
    return type(value) in (float, int) and isfinite(value)


def _materials(model, elastic_range):
    if elastic_range is None:
        return ()
    if (not isinstance(elastic_range, dict) or not elastic_range or set(elastic_range)-{"E_Pa", "nu"}):
        raise ValueError("elastic_range needs E_Pa or nu intervals")
    for key, pair in elastic_range.items():
        if (not isinstance(pair, (tuple, list)) or len(pair) != 2 or not all(map(_number, pair))
                or pair[0] > pair[1] or (key == "nu" and not -1 < pair[0] <= pair[1] < .5)
                or (key == "E_Pa" and pair[0] <= 0)):
            raise ValueError(f"invalid elastic_range interval for {key}")
    return tuple(replace(model, modulus=e, nu=v)
                 for e, v in product(elastic_range.get("E_Pa", [model.modulus]),
                                     elastic_range.get("nu", [model.nu])))


def _pressure_ranges(d, moments, bulk, variance, W, K, stiffnesses, beta=None, weights=None):
    """Pressure ball for an interval of positive spring densities."""
    count, times, pixels, _ = d.shape
    if beta is None:
        beta = 1/(2*np.arange(times-1)+1)
    m = .5-beta/6

    def blend(values):
        return (1-m)*values[:, :-1]+m*values[:, 1:]

    product_bound = _switch(d.reshape(count, times, -1), beta, W)
    def average(values):
        return np.average(blend(values), axis=1, weights=weights)

    nominal = np.stack([average(moments[:, :, i]) for i in range(3)], axis=1)
    if stiffnesses is None:
        square = blend(K*bulk+K**2*variance).max(axis=0)/4+K**2*product_bound
        return nominal, square
    # Pixel pressure q=K*positive and the subpixel discrepancy e are
    # orthogonal, including after interpolation. At stiffness k use
    # e' = e+(1/K-1/k)q in the pressure ball centered on q+k*e'/2.
    positive = np.maximum(d, 0.)
    mean_square = W**2*np.mean(positive**2, axis=(2, 3))
    arm = W*((np.arange(pixels)+.5)/pixels-.5)
    pixel = np.stack([K*W**2*average(np.mean(positive*g, axis=(2, 3)))
                      for g in (1., arm[:, None], arm)], axis=1)
    centers, squares = [], []
    for k in stiffnesses:
        centers.append(k/K*nominal+.5*(1.-k/K)*pixel)
        error = k*bulk+k**2*variance+(k-K)**2*mean_square
        squares.append(blend(error).max(axis=0)/4+k*K*product_bound)
    # Centers are affine and the squared radius is convex in stiffness.
    return np.vstack(centers), np.maximum(*squares)


def _summary(values, radius, W, tails=0.):
    low = values-radius-tails*np.array([0., W/2, W/2])
    high = values+radius+tails*np.array([1., W/2, W/2])
    offset = None
    if low[:, 0].min() > 0.:
        # For fixed choices of moment and impulse ends, each quotient
        # is linear fractional, so it takes its extrema at vertices.
        ends = np.stack((low, high), axis=2)
        ratios = ends[:, 1:, :, None]/ends[:, :1, None, :]
        axes = (0, 2, 3)
        offset = np.column_stack((ratios.min(axis=axes), ratios.max(axis=axes))).tolist()
    return dict(impulse_N_s=[max(0., float(low[:, 0].min())), float(high[:, 0].max())],
                centered_moment_N_m_s=np.column_stack([low[:, 1:].min(axis=0), high[:, 1:].max(axis=0)]).tolist(),
                offset_m=offset)


def _model(length_m, width_m, E_Pa, stiffness_N_m3, normal, nu, elastic_range, stiffness_range_N_m3,
           guide_min_N_m3=None):
    if not _number(nu) or not -1 < nu < .5:
        raise ValueError("Poisson ratio nu must lie strictly between -1 and 0.5")
    if not all(_number(x) and x > 0 for x in (length_m, width_m, E_Pa, stiffness_N_m3)):
        raise ValueError("positive dimensions and stiffnesses required")
    if (not isinstance(normal, (tuple, list)) or len(normal) != 3 or not all(map(_number, normal))
            or normal[0] <= 0 or normal[2] != 0 or not isfinite(hypot(*normal))):
        raise ValueError("use a finite stop normal in the xy plane with positive x component")
    springs = stiffness_range_N_m3
    if springs is not None and (not isinstance(springs, (list, tuple)) or len(springs) != 2
                                or not all(map(_number, springs)) or not 0 < springs[0] <= springs[1]):
        raise ValueError("stiffness_range_N_m3 requires an ordered positive interval")
    W, K = width_m, stiffness_N_m3
    nx, ny = [float(x/hypot(*normal)) for x in normal[:2]]
    if guide_min_N_m3 is not None and (not _number(guide_min_N_m3) or guide_min_N_m3 <= 0.):
        raise ValueError("positive finite guide_min_N_m3 required")
    model = Model(length_m, W, E_Pa, K, nx, ny, 0., 0., nu, guide_min=guide_min_N_m3)
    materials = _materials(model, elastic_range)
    return model, materials


def solve(length_m, width_m, E_Pa, stiffness_N_m3, normal, peak_m, fall_m_s2,
          time_range_s, half_window_s, vertices, *, nu=0., elastic_range=None, stiffness_range_N_m3=None,
          degree=4, pixels=32, panels=32, guide_min_N_m3=None):
    """Bound a quasistatic pulse centered at t=0. Use constant loads and optional transverse gradients of axial free strain."""
    model, materials = _model(length_m, width_m, E_Pa, stiffness_N_m3, normal, nu,
                              elastic_range, stiffness_range_N_m3, guide_min_N_m3)
    model = replace(model, peak=peak_m, fall=fall_m_s2)
    W, K, springs = width_m, stiffness_N_m3, stiffness_range_N_m3
    if not _number(peak_m) or not all(_number(x) and x > 0 for x in (fall_m_s2, half_window_s)):
        raise ValueError("finite peak and positive quadratic fall and half window required")
    if (not isinstance(time_range_s, (tuple, list)) or len(time_range_s) != 2
            or not all(map(_number, time_range_s)) or time_range_s[0] > -half_window_s
            or time_range_s[1] < half_window_s or not isfinite(time_range_s[1]-time_range_s[0])):
        raise ValueError("time range must include the whole symmetric window")
    tail_duration = (time_range_s[1]-half_window_s)+(-time_range_s[0]-half_window_s)
    if not all(type(n) is int and n >= 1 for n in (degree, pixels, panels)) or degree < 3:
        raise ValueError("integer degree >= 3 and positive integer pixels and panels required")
    keys = ("load_N", "skew_m", "gap_change_m")
    gradient = "axial_strain_gradient_per_m"
    if not isinstance(vertices, (list, tuple)) or not vertices:
        raise ValueError("at least one guide vertex required")
    for vertex in vertices:
        if (not isinstance(vertex, dict) or set(vertex)-{gradient} != set(keys)
                or not all(_number(vertex[k]) for k in keys)):
            raise ValueError("give vertices with finite load_N, skew_m and gap_change_m")
        pair = vertex.get(gradient, (0., 0.))
        if not isinstance(pair, (tuple, list)) or len(pair) != 2 or not all(map(_number, pair)):
            raise ValueError("axial_strain_gradient_per_m requires y and z components")
    x, scale, remainder = space(degree, model)
    times = np.linspace(0., half_window_s, panels+1)
    rows = []
    for vertex in vertices:
        load, skew, gap = (vertex[k] for k in keys)
        gy, gz = vertex.get(gradient, (0., 0.))
        state = replace(model, gy=gy, gz=gz)
        u, end = trials(degree, skew, load, times, gap, state, detach_last=tail_duration > 0.)
        rows.append([snapshot(degree, x, scale, remainder, pixels, skew, load, t, v, a, gap, state, materials)
                     for t, v, a in zip(times, u, end)])
    d, moments, bulk, variance, upper = [
        np.array([[sample[i] for sample in row] for row in rows]) for i in range(5)]
    if tail_duration and np.any(upper[:, -1] >= 0):
        raise ValueError("no common tail clearance, extend half_window_s or inspect detached inputs")
    # Combine trial fields with the same weights across all times.
    # R is convex. A ratio of positive affine functions is bounded
    # by its vertex ratios, so this covers every tail.
    tails = np.max(tail_duration*bulk[:, -1]/(-4*upper[:, -1])) if tail_duration else 0.
    values, square = _pressure_ranges(d, moments, bulk, variance, W, K, springs)
    radius = np.sqrt(square).mean()*W*np.array([1., W/np.sqrt(12), W/np.sqrt(12)])
    radius *= 2*half_window_s
    values *= 2*half_window_s
    extra = {"elastic_range": elastic_range} if materials else {}
    if springs is not None:
        extra["stiffness_range_N_m3"] = list(springs)
    return dict(**extra, vertices=list(vertices), normal=[model.nx, model.ny, 0.], degree=degree, pixels=pixels, panels=panels,
                **_summary(values, radius, W, tails), tail_impulse_upper_N_s=float(tails),
                tail_clearance_m=float(-upper[:, -1].max()) if tail_duration else None)
