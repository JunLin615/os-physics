"""Recover a single rod from a relaxed shared-clock proposal and refit it."""
from fractions import Fraction as Q
from itertools import product
import json

import numpy as np

from benchmarks.fin_clock_domain import Filter, relax, witness
from benchmarks.fin_clock_residual import integrate
from benchmarks.fin_galerkin import ports
from benchmarks.fin_joint_clock import channel
from benchmarks.fin_ramps import integrate as direct
from os_physics import solve


def material(rod, relative, weights, fields):
    """Map the proposed mixture to one set of admissible coefficients."""
    weights = [max(Q(), Q(w)) for w in weights]
    total = sum(weights)
    if total == 0:
        raise ValueError("empty corner mixture")
    result = {}
    for k, field in enumerate(fields):
        signs = product((-1, 1), repeat=len(fields))
        mean = sum(w*s[k] for w, s in zip(weights, signs, strict=True))/total
        centre = Q(rod[field])
        radius = centre*Q(relative)
        value = float(centre+mean*radius)
        if abs(Q(value)-centre) > radius:
            value = float(np.nextafter(value, float(centre)))
        if abs(Q(value)-centre) > radius:
            raise ArithmeticError("trial coefficient outside the specified box")
        result[field] = value
    return result


def recover(rod, runs, relative, filters, data, hulls, allowance, fields, *, audit_space=False,
            cover_time=False):
    centre, half = np.array([.12, 20., 0.]), np.array([.02, 20., .5])
    proposal = {}
    tangent, point = relax(filters, data, centre, half, 1.+allowance, tangent_only=True,
                           hulls=hulls, proposal=proposal)
    point = np.clip(point, [.10, 0., -.5], [.14, 40., .5])
    if cover_time:
        from benchmarks.fin_clock_cover import feasible
        point = feasible(point)
    coefficients = material(rod, relative, proposal["weights"], fields)
    changed = dict(rod, **coefficients)
    evaluate = ports
    if audit_space:
        from benchmarks.fin_clock_space import audited_ports
        evaluate = audited_ports
    trial = []
    for i, run in enumerate(runs):
        z, radius = evaluate(changed, run["frequency_Hz"], 12)
        trial.append([Filter(run, i, j, z[j], integrator=integrate, port_error=radius[j])
                      for j in (1, 0)])
    fit = witness(trial, data, point)

    # Independent continuum transfer and real ODE at the same settings,
    # including the actual complex drive and both fitted offsets.
    response = solve(dict(changed, kind="fin_impedance",
                          frequency_Hz=[run["frequency_Hz"] for run in runs]))
    ports_ref = (np.array(response["real_K_W"])+1j*np.array(response["imag_K_W"]))[:, 2:, 0]
    for i, row in enumerate(fit["runs"]):
        drive = complex(*row["drive_mW"])*.001
        actual = np.concatenate([
            1e6*direct(runs[i]["frequency_Hz"], *channel(runs[i], i, j, *point),
                       drive*ports_ref[i, j])+offset
            for j, offset in zip((1, 0), row["offsets_uK"], strict=True)])
        row["continuum_errors_uK"] = (actual-1e6*data[i]).tolist()
    return dict(coefficients=coefficients, tangent_uK=tangent, fit=fit,
                upper_uK=fit["residual_uK"]+allowance)


if __name__ == "__main__":
    from benchmarks.fin_clock_material import compare
    for e in (1e-5, 7e-5, 1e-4, 1e-3):
        row = compare(e, budget=0, coherent=True, trial=True)
        print(json.dumps(dict(relative=e, **row["material_trial"]), allow_nan=False))
