"""Continuous in time, piecewise constant heat on an imported linear solid."""
from math import fsum

import numpy as np
from scipy.linalg import block_diag, eigh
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
    x, free, stiffness, loads, capacities = _system(case)
    times = case["times_s"]
    if sensor is None:
        weights = _area_weights(x, triangles)
    else:
        weights = _sensor(x, triangles, case["structure"]["frame"], **sensor, **limits)
    return {name: _history(stiffness, cap, loads, times, case["reference_K"], free,
                           weights, alarm, probe_tau_s) for name, cap in capacities.items()}, weights.tolist()


def _system(case):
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
    capacities = dict(lumped=np.diag(lumped[free]),
                      consistent=consistent[free][:, free].toarray())
    return x, free, H[free][:, free].toarray(), loads, capacities


def _history(stiffness, capacity, loads, times, reference, free, weights, alarm, probe_tau_s):
    rate, modes = eigh(stiffness, capacity)
    state = np.zeros(len(rate))
    base = np.full(len(free), reference, float)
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


def loaded(case, triangles, sensor, spec, alarm, **limits):
    """Isothermal bead exchanging heat locally over the clipped footprint."""
    spec = spec.copy()
    shield = spec.pop("exclude_bath", False)
    front = [b for b in case.get("thermal_baths", ()) if b["faces"] == triangles]
    if type(shield) is not bool or (shield and len(front) != 1):
        raise ValueError("exclude_bath must be boolean and shielding requires surface_h_W_m2K")
    required = {"capacity_J_K", "contact_W_m2K"}
    if (not required <= spec.keys() or spec.keys()-required-{"lead_W_K", "wire_J_K"}
            or any(type(v) not in (float, int) or not np.isfinite(v) or v < 0
                   for v in spec.values()) or not all(spec[k] for k in required)):
        raise ValueError("give positive capacity_J_K and contact_W_m2K and nonnegative lead_W_K, wire_J_K")
    x, free, stiffness, loads, capacities = _system(case)
    C, h, lead = spec["capacity_J_K"], spec["contact_W_m2K"], spec.get("lead_W_K", 0.)
    wire = spec.get("wire_J_K", 0.)
    if wire and not lead:
        raise ValueError("wire_J_K requires positive lead_W_K")
    weights, matrix = _sensor(x, triangles, case["structure"]["frame"], **sensor,
                              **limits, contact=1.)
    active = np.r_[free, True]
    footprint = matrix[active][:, active]
    operator = block_diag(stiffness, lead)+h*footprint
    if shield:
        # Remove only the solid-solid Robin block on the covered strip.
        # The bath and initial temperature coincide, so the relative load is zero.
        bath, = front
        operator[:-1, :-1] -= bath["h_W_m2K"]*footprint[:-1, :-1]
    if wire:
        # Append wire after the bead internally. Split the original lead
        # into two equal resistances and retain the bead capacity.
        operator = block_diag(operator, 0.)
        operator[-2:, -2:] += lead*np.array([[1., -2.], [-2., 4.]])
        active = np.r_[active, True]
    gauge = np.zeros(len(active))
    gauge[len(x)] = 1.
    rhs = np.pad(loads, ((0, 0), (0, len(active)-len(x))))
    result = {}
    base = case["reference_K"]
    for name, cap in capacities.items():
        mass = block_diag(cap, C, wire) if wire else block_diag(cap, C)
        row = _history(operator, mass, rhs, case["times_s"], base, active, gauge, alarm, None)
        if wire:
            # Preserve the solid+bead layout for existing field consumers.
            row["wire_history_K"] = [v.pop() for v in row["history_K"]]
            row["wire_mean_K"] = [v.pop() for v in row["interval_mean_K"]]
        for i, (obs, mean, dt) in enumerate(zip(row["observation"], row["interval_mean_K"],
                                               np.diff(case["times_s"]), strict=True)):
            surface = float(weights @ (np.array(mean[:-1])-base))
            contact = h*matrix[-1, -1]*(surface-(mean[-1]-base))*dt
            loss = lead*(mean[-1]-base)*dt
            if wire:
                w = row["wire_mean_K"][i]
                start, end = row["wire_history_K"][i:i+2]
                loss = 2*lead*(mean[-1]-w)*dt
                bath_loss = 2*lead*(w-base)*dt
                energy = wire*(end-start)
                obs.update(wire_bath_J=float(bath_loss), wire_stored_J=energy,
                           wire_residual_J=float(loss-bath_loss-energy))
            stored = C*(obs["end_K"]-obs["start_K"])
            obs.update(surface_mean_K=base+surface, contact_J=float(contact),
                       lead_J=float(loss), stored_J=stored, residual_J=float(contact-loss-stored))
        result[name] = row
    return result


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


def _sensor(x, triangles, frame, *, nodes_m, faces, tolerance_m, coverage_tolerance, contact=None):
    """Clip uniform detector sensitivity to a registered face, rejecting holes."""
    from .overlap import solve
    ids = np.unique(triangles)
    patch = dict(nodes_m=x[ids], triangles=np.searchsorted(ids, triangles)[:, ::-1])
    sensor = dict(nodes_m=nodes_m, triangles=faces)
    audit = solve(frame, sensor, patch, flux_W_m2=np.ones(len(nodes_m)), samples=contact is not None,
                  require_full=False, tolerance_m=tolerance_m,
                  coverage_tolerance=coverage_tolerance)
    if audit["a"]["uncovered_faces"] or audit["area_m2"] <= 0:
        raise ValueError("sensor not covered by observation surface")
    weights = np.zeros(len(x))
    weights[ids] = np.asarray(audit["b"]["power_W"])/audit["area_m2"]
    if contact is None:
        return weights
    # Integrate h (T(x)-p)^2 with positive degree-two quadrature on each
    # intersection triangle. Keep the fixed vertices until after assembly.
    matrix = np.zeros((len(x)+1, len(x)+1))
    for sample in audit["samples"]:
        face = ids[patch["triangles"][sample["b_face"]]]
        index = np.r_[face, len(x)]
        shape = np.column_stack((sample["b_shape"], -np.ones(3)))
        matrix[np.ix_(index, index)] += contact*sample["weight_m2"]*(shape.T @ shape)
    return weights, matrix
