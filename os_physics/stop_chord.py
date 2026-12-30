"""Conditional pressure impulse bounds between rebalanced affine-load states."""
from math import fsum

import numpy as np

from .contact_heat import _inputs, _positive
from .stop_motion import _table


def _cross(a, b):
    """Triangle mean of positive(a) positive(-b) for two affine fields."""
    result = 0.
    for left in _positive(a):
        for right in _positive(-left @ b):
            triangle = right @ left
            p, q = np.maximum(0., triangle @ a), np.maximum(0., -triangle @ b)
            result += abs(np.linalg.det(triangle))*(p.sum()*q.sum()+p @ q)/12
    return result


def _load(faces, area, d, functions):
    """Integrals of the positive penetration times each affine observation."""
    total = np.zeros(functions.shape[1])
    for ids, size in zip(faces, area):
        for triangle in _positive(d[ids]):
            p = np.maximum(0., triangle @ d[ids])
            total += size*abs(np.linalg.det(triangle))*((p.sum()+p) @ (triangle @ functions[ids]))/12
    return total


def solve(nodes_m, faces, stiffness_N_m3, times_s, penetration_m, residual_compliance_J, *,
          time_curvature=None, detached_change_m=None, change_range=None):
    """Fixed planar P1 triangles and linear bulk, common normal, piecewise affine load path."""
    t = np.asarray(times_s)
    if t.ndim != 1 or len(t) < 2:
        raise ValueError("two or more times required")
    t = _table(t, t.shape, "times_s")
    if np.any(np.diff(t) <= 0.) or not np.isfinite(t[-1]-t[0]):
        raise ValueError("strictly increasing times with finite duration required")
    k = stiffness_N_m3
    if type(k) not in (float, int) or not 0 < k < np.inf:
        raise ValueError("positive finite stiffness_N_m3 required")
    x = np.asarray(nodes_m)
    if x.ndim != 2 or x.shape[1] != 3:
        raise ValueError("three coordinates per node required")
    x = _table(x, x.shape, "nodes_m")
    d = _table(penetration_m, (len(t), len(x)), "penetration_m")
    residual = _table(residual_compliance_J, t.shape, "residual_compliance_J", True)
    beta = np.zeros(len(t)-1) if time_curvature is None else _table(
        time_curvature, (len(t)-1,), "time_curvature")
    if np.any(abs(beta) > 1):
        raise ValueError("time_curvature must be between -1 and 1")
    ids, _, area = _inputs(x, faces, d[0], 0., 0.)
    center = np.average(x[ids].mean(axis=1), axis=0, weights=area)
    functions = np.column_stack((np.ones(len(x)), x-center))
    g = functions[ids]
    norms = np.sqrt(area @ (g.sum(axis=1)**2+(g*g).sum(axis=1))/12)
    loads = k*np.array([_load(ids, area, row, functions) for row in d])
    estimates, errors = [], []
    for i, (dt, curve) in enumerate(zip(np.diff(t), beta)):
        a, b = d[i], d[i+1]
        change = fsum(size*(_cross(a[j], b[j])+_cross(b[j], a[j])) for j, size in zip(ids, area))
        # s(x)=x+curve*x*(x-1), x in [0,1]. Average s and s(1-s).
        mean, mixed = .5-curve/6, 1/6-curve**2/30
        estimates.append(dt*((1-mean)*loads[i]+mean*loads[i+1]))
        bulk = (1-mean)*residual[i]+mean*residual[i+1]
        errors.append(dt*np.sqrt(k*(k*mixed*change+bulk/4)))
    values = np.sum(estimates, axis=0)
    radii = fsum(errors)*norms
    bounds = np.column_stack((values-radii, values+radii))
    interval_errors = norms[0]*np.asarray(errors)
    extra = {}
    if (detached_change_m is None) != (change_range is None):
        raise ValueError("use detached_change_m and change_range together")
    if detached_change_m is not None:
        change = _table(detached_change_m, (len(x),), "detached_change_m")[ids]
        factors = _table(change_range, (2,), "change_range")
        if factors[0] > factors[1]:
            raise ValueError("increasing change_range required")
        # Compare the nominal chord directly to the modified equilibrium.
        # Completing the pressure square shifts its center by k*change/2.
        half = .5*k*change
        shift = area @ (half.sum(axis=1)[:, None]*g.sum(axis=1)
                        +(half[..., None]*g).sum(axis=1))/12
        norm = np.sqrt(area @ (half.sum(axis=1)**2+(half*half).sum(axis=1))/12)
        sides = []
        for factor in factors:
            nominal = values+(t[-1]-t[0])*factor*shift
            radius = norms*fsum(np.hypot(errors, factor*norm*np.diff(t)))
            sides.append(np.column_stack((nominal-radius, nominal+radius)))
        # The lower function is concave and the upper convex in factor.
        bounds = np.column_stack((np.minimum(sides[0][:, 0], sides[1][:, 0]),
                                  np.maximum(sides[0][:, 1], sides[1][:, 1])))
        largest = max(abs(factors))
        interval_errors = (norms[0]*np.hypot(errors, largest*norm*np.diff(t))
                           +abs(shift[0])*largest*np.diff(t))
        extra.update(change_range=factors.tolist(), nominal_impulse_error_N_s=float(radii[0]))
    bounds[0, 0] = max(0., bounds[0, 0])
    location = None
    if bounds[0, 0] > 0.:
        ratios = bounds[1:, :, None]/bounds[0]
        location = np.column_stack([center+ratios.min(axis=(1, 2)), center+ratios.max(axis=(1, 2))]).tolist()
    return dict(reference_m=center.tolist(), impulse_N_s=bounds[0].tolist(),
                centered_first_moment_N_m_s=bounds[1:].tolist(), impulse_center_m=location,
                chord_impulse_N_s=float(values[0]),
                impulse_error_N_s=fsum(interval_errors) if extra else float(radii[0]),
                interval_errors_N_s=interval_errors.tolist(), **extra)
