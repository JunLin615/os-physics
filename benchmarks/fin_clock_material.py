"""Material boxes and regenerated targets for the two synthetic fin clock runs."""
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path

import numpy as np

from benchmarks.fin_clock_domain import Filter, search
from benchmarks.fin_clock_residual import integrate
from benchmarks.fin_galerkin import ports
from benchmarks.fin_joint_clock import target
from os_physics import solve


FIELDS = ("axial_W_m_K", "capacity_J_m_K", "side_W_m_K")


def material_box(rod, frequency, relative, degree=12, *, return_hull=False, sharp=False,
                 audit_space=False, variance=False):
    """Hold geometry and probes fixed, enclose independent rod coefficients."""
    if type(sharp) is not bool:
        raise ValueError("sharp must be boolean")
    if not np.isfinite(relative) or not 0 <= relative < 1:
        raise ValueError("relative radius must be in [0,1)")
    if type(audit_space) is not bool or type(variance) is not bool:
        raise ValueError("audit_space and variance must be boolean")
    evaluate = ports
    if audit_space:
        from benchmarks.fin_clock_space import audited_ports
        evaluate = audited_ports
    centre, nominal = evaluate(rod, frequency, degree)
    corners, shifts, errors = [], [], []
    if relative:
        values = [Q(rod[k]) if audit_space else rod[k] for k in FIELDS]
        epsilon = Q(relative) if audit_space else relative
        for signs in product((-1, 1), repeat=len(FIELDS)):
            changed = {k: v*(1+epsilon*s) for k, v, s in zip(FIELDS, values, signs, strict=True)}
            z, error = evaluate(dict(rod, **changed), frequency, degree)
            corners.append(abs(z-centre)+error)
            shifts.append(z-centre)
            errors.append(error)
    edge = np.max(corners, axis=0) if corners else nominal

    # In the nominal K + omega*M norm, the inverse costs at most
    # sqrt(2)/(1-relative) by a -pi/4 rotation. Average the second-order
    # resolvent identity about the unknown material over the eight vertices.
    # Linear terms cancel. The mean squared infinity distance is bounded
    # by the sum of the three coordinate variances.
    length, h, k = rod["length_m"], rod["side_W_m_K"], rod["axial_W_m_K"]
    left = np.sqrt(1/(length*h)+length/k)
    traces = np.array([np.sqrt(1/p["contact_W_K"]+1/(h*np.diff(p["span_m"])[0]))
                       for p in rod["probes"]])
    if sharp:
        # The endpoint evaluator in the nominal rod energy has a cosh
        # representer. Its squared norm also bounds every interior trace.
        loss = h+2*np.pi*frequency*rod["capacity_J_m_K"]
        trace_sq = 1/(np.sqrt(k*loss)*np.tanh(length*np.sqrt(loss/k)))
        left = np.sqrt(trace_sq)
        traces = np.array([np.sqrt(1/p["contact_W_K"]+
                                   min(trace_sq, 1/(loss*np.diff(p["span_m"])[0])))
                           for p in rod["probes"]])
    # Alternatively bound E||B u||² and E||B* v||² before taking the
    # supremum over u, v. Independent signs and sum A_i² <= I for
    # normalized positive material forms reduce the factor to one.
    factor = 1 if variance else len(FIELDS)
    rest = left*traces*(np.sqrt(2)/(1-relative))**3*factor*relative**2
    if return_hull:
        if not np.all(centre):
            raise ValueError("material hull requires nonzero nominal ports")
        vertices = np.array(shifts).T/centre[:, None] if shifts else np.zeros((len(centre), 8))
        residual = (np.max(errors, axis=0) if errors else nominal)+rest
        return centre, nominal, edge, rest, vertices, residual/abs(centre)
    return centre, nominal, edge, rest


def compare(relative=1e-7, budget=128, *, coherent=False, check_lp=False, trial=False,
            sharp=False, audit_space=False, variance=False, check_assembly=False,
            cover_time=False, audit_hull=False):
    """Keep the generated targets nominal, vary material on the fitted side."""
    if type(audit_hull) is not bool or (audit_hull and not all(
            flag is True for flag in (coherent, sharp, audit_space, variance))):
        raise ValueError("audit_hull requires coherent, sharp, audit_space and variance")
    if type(cover_time) is not bool:
        raise ValueError("cover_time must be boolean")
    if type(check_assembly) is not bool or (check_assembly and not check_lp):
        raise ValueError("assembly checking requires checked LP bounds")
    if type(trial) is not bool or (trial and not coherent):
        raise ValueError("trial requires coherent material corners")
    if type(coherent) is not bool:
        raise ValueError("coherent must be boolean")
    if type(budget) is not int or budget < 0:
        raise ValueError("use a nonnegative integer box budget")
    model = json.loads((Path(__file__).parents[1]/"examples/fin_channels.json").read_text())
    rod = model["loaded_cover"]["rod"]
    runs = model["runs"]
    frequencies = [run["frequency_Hz"] for run in runs]
    response = solve(dict(rod, kind="fin_impedance", frequency_Hz=frequencies))
    ref = (np.array(response["real_K_W"])+1j*np.array(response["imag_K_W"]))[:, 2:, 0]
    clocks = ((.11, 0.), (.13, 40.))
    controls, filters, data, hulls = [], [], [], []
    for i, (run, clock) in enumerate(zip(runs, clocks, strict=True)):
        f = frequencies[i]
        readings = target(run, i, ref[i], *clock)
        data.append(readings)
        if audit_hull:
            from benchmarks.fin_clock_hull import audited_hull
            box = audited_hull(rod, f, relative)
        else:
            box = material_box(rod, f, relative, return_hull=coherent, sharp=sharp,
                               audit_space=audit_space, variance=variance)
        z, nominal, edge, rest = box[:4]
        if coherent:
            hulls.append((box[4][[1, 0]], box[5][[1, 0]]))

        def pair(radius):
            return [Filter(run, i, j, z[j], integrator=integrate, port_error=radius[j])
                    for j in (1, 0)]

        # Compare original generated targets against the independently
        # bounded nominal solution at the known synthetic input clocks.
        actual = []
        start = 0
        for ch in pair(nominal):
            result = ch.evaluate([*clock, 0.], np.zeros(3))[0].real
            stop = start+len(result)
            actual.extend(abs(result-1e6*readings[start:stop])+ch.radius)
            start = stop
        filters.append(pair(np.nextafter(edge+rest, np.inf) if audit_hull else edge+rest))
        controls.append(dict(frequency_Hz=f, nominal_K_W=nominal.tolist(),
                             corner_K_W=edge.tolist(), remainder_K_W=rest.tolist(),
                             target_uK=actual, fit_uK=[ch.radius for ch in filters[-1]]))
    allowance = max(max(row["target_uK"]) for row in controls)
    # With exact targets any 1 uK fit must fit generated data within
    # 1+allowance. For a trial in the other direction add the same budget.
    result = search(filters, data, 1.+allowance, budget, hulls=hulls or None,
                    check_lp=check_lp, check_assembly=check_assembly, cover_time=cover_time)
    extra = dict(check_assembly=True) if check_assembly else {}
    if audit_hull:
        extra["audit_hull"] = True
    if cover_time:
        extra["cover_time"] = True
    if trial:
        from benchmarks.fin_clock_trial import recover
        extra["material_trial"] = recover(rod, runs, relative, filters, data, hulls, allowance, FIELDS,
                                          audit_space=audit_space, cover_time=cover_time)
    if audit_space or variance:
        extra.update(audit_space=audit_space, variance=variance)
    return dict(**extra, sharp=sharp, coherent=coherent, relative=relative, fields=FIELDS, clocks=clocks, controls=controls,
                target_allowance_uK=allowance, generated=result,
                trial_upper_uK=result["best"]["residual_uK"]+allowance)


if __name__ == "__main__":
    print(json.dumps([compare(e) for e in (1e-7, 1e-6, 1e-5)], allow_nan=False))
