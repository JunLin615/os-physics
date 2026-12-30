"""Continuum impulse estimates on nonuniform, nonsymmetric quasistatic load paths."""
from dataclasses import replace

import numpy as np

from ._guide_stress import path_trials, snapshot, space
from .stop_guide import _model, _pressure_ranges, _summary
from .stop_motion import _table


def _path(inputs, count, fractions):
    required = {"load_N", "free_m", "skew_m"}
    optional = "axial_strain_gradient_per_m"
    if not isinstance(inputs, dict) or set(inputs)-{optional} != required:
        raise ValueError("each history needs load_N, free_m and skew_m arrays")
    gradient = _table(inputs.get(optional, np.zeros((count, 2))), (count, 2), optional)
    data = np.column_stack([*(_table(inputs[key], (count,), key) for key in ("load_N", "free_m", "skew_m")),
                            gradient])
    s = fractions[:, :, None]
    saved = (1-s)*data[:-1, None, :]+s*data[1:, None, :]
    return np.vstack((saved.reshape(-1, 5), data[-1]))


def _panels(times, curvature, count):
    # Re-express the same quadratic path on each panel with local
    # fraction r+beta*r*(r-1). The nonconstant part scales as 1/count².
    x = np.arange(count)/count
    beta = curvature[:, None]
    s = x+beta*x*(x-1)
    denom = count+(2*np.arange(count)+1-count)*beta
    local = beta/denom
    return s, local.ravel(), np.repeat(np.diff(times)/count, count)


def solve(length_m, width_m, E_Pa, stiffness_N_m3, normal, times_s, histories, *,
          nu=0., time_curvature=None, elastic_range=None, stiffness_range_N_m3=None,
          degree=4, pixels=32, panels=8, axial_strain_error_rms=None, guide_min_N_m3=None, exposures=None):
    """Use one common convex mixture of histories. free_m includes nominal gap."""
    model, materials = _model(length_m, width_m, E_Pa, stiffness_N_m3, normal, nu,
                              elastic_range, stiffness_range_N_m3, guide_min_N_m3)
    if not all(type(n) is int and n >= 1 for n in (degree, pixels, panels)) or degree < 3:
        raise ValueError("integer degree >= 3 and positive integer pixels and panels required")
    if not isinstance(histories, (list, tuple)) or not histories:
        raise ValueError("one or more guide histories required")
    t = np.asarray(times_s)
    if t.ndim != 1 or len(t) < 2:
        raise ValueError("at least two times required")
    t = _table(t, t.shape, "times_s")
    if np.any(np.diff(t) <= 0.) or not np.isfinite(t[-1]-t[0]):
        raise ValueError("strictly increasing times and finite duration required")
    curvature = np.zeros(len(t)-1) if time_curvature is None else _table(
        time_curvature, (len(t)-1,), "time_curvature")
    if np.any(abs(curvature) > 1.):
        raise ValueError("time_curvature must be in [-1, 1]")
    fractions, beta, dt = _panels(t, curvature, panels)
    if np.any(dt == 0):
        raise ValueError("unrepresentable panel duration")
    extra = {}
    impulse_error = np.zeros(len(t)-1)
    if axial_strain_error_rms is not None:
        rms = _table(axial_strain_error_rms, (len(t)-1,), "axial_strain_error_rms", nonnegative=True)
        # Difference of two exact solutions at fixed loads and supports:
        # ||dp||²/k <= (de, du)_C - ||du||²_C <= ||de||²_C / 4.
        longitudinal = max(m.lame_first+2*m.shear for m in materials or (model,))
        spring = stiffness_N_m3 if stiffness_range_N_m3 is None else stiffness_range_N_m3[1]
        impulse_error = .5*width_m**2*np.diff(t)*rms*np.sqrt(spring*longitudinal*length_m)
        if not np.isfinite(impulse_error).all():
            raise ValueError("unrepresentable impulse error")
        extra["strain_impulse_error_N_s"] = impulse_error.tolist()
    paths = [_path(h, len(t), fractions) for h in histories]
    x, scale, remainder = space(degree, model)
    rows = []
    for path in paths:
        u, end = path_trials(degree, model, path)
        row = []
        for (load, free, skew, gy, gz), v, a in zip(path, u, end, strict=True):
            state = replace(model, peak=free, gy=gy, gz=gz)
            row.append(snapshot(degree, x, scale, remainder, pixels, skew, load, 0., v, a, 0., state, materials))
        rows.append(row)
    d, moments, bulk, variance = [
        np.array([[sample[i] for sample in row] for row in rows]) for i in range(4)]

    def report(section):
        weights = dt[section]
        knots = slice(section.start, section.stop+1)
        values, square = _pressure_ranges(d[:, knots], moments[:, knots], bulk[:, knots],
                                          variance[:, knots], width_m, stiffness_N_m3,
                                          stiffness_range_N_m3, beta[section], weights)
        if exposures is not None and section.start==0 and section.stop==len(dt):
            from ._guide_exposure import exposures as evaluate
            extra["exposures"] = evaluate(exposures,t,panels,beta,width_m,stiffness_N_m3,
                                           stiffness_range_N_m3,d,moments,square,impulse_error)
        arm = width_m/np.sqrt(12)
        radius = (weights @ np.sqrt(square))*width_m*np.array([1., arm, arm])
        radius += impulse_error[section.start//panels:section.stop//panels].sum()*np.array([1., arm, arm])
        return _summary(values*weights.sum(), radius, width_m)

    intervals = [report(slice(i*panels, (i+1)*panels)) for i in range(len(t)-1)]
    total = report(slice(0,len(dt)))
    return dict(times_s=t.tolist(), intervals=intervals, degree=degree, pixels=pixels, panels=panels,
                **extra, **total)
