"""Continuous in time, piecewise constant heat on an imported linear solid."""
from math import fsum

import numpy as np
from scipy.linalg import eigh
from scipy.special import exprel, hyp1f1

from . import assembly, _conductivity, _sparse


def _advance(rate, state, forcing, dt):
    """Modal endpoint and time mean including slow and stationary modes."""
    h = rate*dt
    first = exprel(-h)
    # (1 - first)/h, using the local series near the removable singularity.
    second = np.empty_like(h)
    small = abs(h) < .001
    u = h[small]
    second[small] = .5-u*(1/6-u*(1/24-u*(1/120-u/720)))
    second[~small] = (1-first[~small])/h[~small]
    return np.exp(-h)*state + first*(dt*forcing), first*state + second*(dt*forcing)


def compare(case, triangles, alarm=None, sensor=None, probe_tau_s=None, **limits):
    """Called after assembly validation for uniform start and constant thermostat."""
    s = case["structure"]
    x = np.asarray(s["nodes_m"])
    ids = np.asarray(s["tetrahedra"])
    materials = s["material_ids"]
    times = case["times_s"]
    cv = case["capacity_J_m3K"]
    k = _conductivity.field(case["conductivity_W_mK"], len(cv))
    H, _, lumped = assembly._conduction(x, ids, materials, k, times, cv)
    if case.get("thermal_baths"):
        patch = assembly._patch_reader(x, ids)
        for spec in case["thermal_baths"]:
            # The registered bath is fixed at the uniform initial temperature.
            H = H + assembly._bath(x, patch, len(times)-1, **spec)[0]
    free = np.ones(len(x), bool)
    free[list(map(int, case["fixed_K"]))] = False
    if not free.any():
        raise ValueError("thermal comparison requires free nodes")
    volume = abs(np.linalg.det(x[ids[:, 1:]]-x[ids[:, :1]]))/6
    blocks = (volume*np.asarray(cv)[materials])[:, None, None]*(1+np.eye(4))/20
    consistent = _sparse.matrix(ids, blocks, len(x))
    loads = np.zeros((len(times)-1, len(x)))
    for source in case["additional_sources"].values():
        loads += np.outer(source["power_scale"], source["integrated_surface"]["nodal_power_W"])
    if sensor is None:
        weights = _area_weights(x, triangles)
    else:
        weights = _sensor(x, triangles, s["frame"], **sensor, **limits)
    stiffness = H[free][:, free].toarray()

    def history(capacity):
        rate, modes = eigh(stiffness, capacity)
        state = np.zeros(len(rate))
        base = np.full(len(x), case["reference_K"], float)
        end = [base.tolist()]
        means = []
        observation = weights[free] @ modes
        gauge = []
        probe = float(base[0])
        for dt, load in zip(np.diff(times), loads):
            forcing = modes.T @ load[free]
            start = float(base[0]+observation @ state)
            row = dict(start_K=start)
            if alarm is not None:
                row["alarm"] = _coverage(rate, observation*(forcing-rate*state),
                                         start, dt, **alarm)
            state_before = state
            state, average = _advance(rate, state, forcing, dt)
            row.update(mean_K=float(base[0]+observation @ average),
                       end_K=float(base[0]+observation @ state))
            if probe_tau_s is not None:
                derivative = observation*(forcing-rate*state_before)
                row["probe"] = _probe(rate, derivative, start, probe, dt, probe_tau_s,
                                      row["mean_K"], alarm)
                probe = row["probe"]["end_K"]
            gauge.append(row)
            for coeff, records in ((state, end), (average, means)):
                row = base.copy()
                row[free] += modes @ coeff
                if not np.isfinite(row).all() or min(row) <= 0:
                    raise ValueError("nonphysical modal temperature, check mesh and forcing")
                records.append(row.tolist())
        return dict(observation=gauge, history_K=end, interval_mean_K=means, rate_per_s=rate.tolist())

    return dict(lumped=history(np.diag(lumped[free])),
                consistent=history(consistent[free][:, free].toarray())), weights.tolist()


def _coverage(rate, derivative, initial, width, threshold_K, resolution_s,
              allowance_K=0., max_panels=4096):
    """Enclose time above threshold by summing monotone modal increments."""
    def terms(t):
        return derivative*(t*exprel(-rate*t))
    return _enclose(terms, initial, width, threshold_K, resolution_s, allowance_K, max_panels)


def _probe(rate, derivative, start, probe, width, tau, mean, alarm):
    # Filter each monotone increment separately. Divided differences of
    # exponentials also work for zero rates and coincident thermal/probe poles.
    b = 1./tau
    def terms(t):
        u = b*t
        if u < 1.e-3:
            # Expand 1-exp(-u*(1-x)) inside the convolution. This avoids
            # losing the small response that is scaled by tau in the mean.
            z = -rate*t
            ramp = t*u*(hyp1f1(1, 3, z)/2-u*(hyp1f1(1, 4, z)/6
                        -u*(hyp1f1(1, 5, z)/24-u*hyp1f1(1, 6, z)/120)))
        else:
            kernel = t*np.exp(-np.minimum(rate, b)*t)*exprel(-abs(rate-b)*t)
            ramp = t*exprel(-rate*t)-kernel
        return np.r_[(start-probe)*(-np.expm1(-u)), derivative*ramp]
    delta = float(terms(width).sum())
    row = dict(start_K=probe, end_K=probe+delta, mean_K=mean-tau*delta/width)
    if alarm is not None:
        row["alarm"] = _enclose(terms, probe, width, **alarm)
    return row


def _enclose(terms, initial, width, threshold_K, resolution_s, allowance_K=0., max_panels=4096):
    """Each signed component of terms(t) must be monotone on this interval."""
    if (not 0 < threshold_K < np.inf or not 0 < resolution_s < np.inf
            or not 0 <= allowance_K < np.inf or type(max_panels) is not int or max_panels < 1):
        raise ValueError("need positive threshold, time resolution and budget, nonnegative allowance")
    # Sum per-mode endpoint minima/maxima before deciding any subinterval.
    stack = [(0., width)]
    count = 0
    hot, unresolved = [], []
    while stack:
        a, b = stack.pop()
        count += 1
        left = terms(a)
        right = terms(b)
        lo = initial+np.minimum(left, right).sum()-allowance_K
        hi = initial+np.maximum(left, right).sum()+allowance_K
        m = (a+b)/2
        if lo > threshold_K:
            hot.append(b-a)
        elif hi <= threshold_K:
            continue
        elif b-a <= resolution_s or not a < m < b or count+len(stack)+2 > max_panels:
            unresolved.append([float(a), float(b)])
        else:
            stack.extend(((m, b), (a, m)))
    lower = fsum(hot)
    upper = fsum([lower]+[b-a for a, b in unresolved])
    return dict(duration_s=[lower, upper], unresolved_local_s=unresolved, panels=count)


def _area_weights(x, triangles):
    a, b, c = x[triangles].transpose(1, 0, 2)
    area = np.linalg.norm(np.cross(b-a, c-a), axis=1)/2
    weights = np.zeros(len(x))
    np.add.at(weights, triangles, area[:, None]/3)
    return weights/area.sum()


def _sensor(x, triangles, frame, *, nodes_m, faces, tolerance_m, coverage_tolerance):
    """Clip uniform detector sensitivity to a registered face, rejecting holes."""
    from .overlap import solve
    ids = np.unique(triangles)
    patch = dict(nodes_m=x[ids], triangles=np.searchsorted(ids, triangles)[:, ::-1])
    sensor = dict(nodes_m=nodes_m, triangles=faces)
    audit = solve(frame, sensor, patch, flux_W_m2=np.ones(len(nodes_m)),
                  require_full=False, tolerance_m=tolerance_m,
                  coverage_tolerance=coverage_tolerance)
    if audit["a"]["uncovered_faces"] or audit["area_m2"] <= 0:
        raise ValueError("sensor not covered by observation surface")
    weights = np.zeros(len(x))
    weights[ids] = np.asarray(audit["b"]["power_W"])/audit["area_m2"]
    return weights
