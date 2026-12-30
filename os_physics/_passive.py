"""Reciprocal normal thermoelasticity for sampled sliding contact."""
from math import fsum

import numpy as np

from ._fluid import Fluid


def _exchange(temperature, gain, force):
    """Boundary term in the integration by parts of T_j G_ij dN_i."""
    return np.diff(temperature*(force @ gain), axis=0)


def iterate(base, prescribed, gain, kn, network, tolerance, limit, replay):
    gain = np.asarray(gain, float)
    trial = np.array(base["thermal"]["history_K"], float)
    if gain.shape != (len(kn), trial.shape[1]) or not np.isfinite(gain).all():
        raise ValueError("thermal_closure_m_K requires finite gains per point and thermal node")
    if not np.isscalar(tolerance) or not np.isfinite(tolerance) or tolerance <= 0:
        raise ValueError("positive passive_tolerance_K required")
    if type(limit) is not int or limit < 1:
        raise ValueError("feedback_iterations must be a positive integer")
    free = np.ones(trial.shape[1], bool)
    for node in network.get("fixed_K") or {}:
        free[int(node)] = False
    constant = network.get("capacity_J_K")
    capacity = np.zeros(len(free)) if constant is None else np.array(constant, float)
    for group in base["thermal"].get("solid_storage", []):
        capacity[group["nodes"]] = min(group["cp_J_kgK"])*np.asarray(group["mass_kg"])
    for stream in network.get("coolant_streams", ()):
        if "fluid" in stream:
            # Piecewise linear cp attains its minimum at a table knot.
            minimum = min(Fluid(**stream["fluid"]).summary["cp_J_kgK"])
            capacity[stream["nodes"]] = minimum*np.asarray(stream["inventory_kg"])
    capacity = capacity[free]
    errors = []
    status = "iteration_limit"
    for _ in range(limit):
        # Conservative sufficient bound on positive constrained heat capacity:
        # diag(C/T) - G.T diag(kn) G > 0 even with all points active.
        closure = prescribed + (trial-trial[0]) @ gain.T
        force = kn*np.maximum(closure, 0.)
        fraction = np.ones_like(force[1:])
        crossing = (closure[:-1] > 0) != (closure[1:] > 0)
        fraction[crossing] = (np.maximum(closure[:-1], closure[1:])[crossing]
                              / abs(np.diff(closure, axis=0)[crossing]))
        mean = .5*(force[:-1]+force[1:])*fraction
        # Subtract the integral of N_i G_ij dT_j, including partial contact.
        heat = _exchange(trial, gain, force) - np.diff(trial, axis=0)*(mean @ gain)
        candidate = replay(closure, heat)
        actual = np.array(candidate["thermal"]["history_K"])
        if free.any():
            upper = np.maximum(trial, actual).max(axis=0)[free]
            scaled = np.sqrt(kn[:, None])*gain[:, free]*np.sqrt(upper/capacity)
            if np.linalg.norm(scaled, 2) >= 1:
                raise ValueError("cannot certify positive constrained heat capacity, check gain and stiffness")
        residual = actual-trial
        errors.append(float(np.max(abs(residual))))
        if errors[-1] <= tolerance:
            status = "converged"
            break
        trial = actual

    # Correct the actuator ledger using actual temperatures. A finite fixed
    # point error therefore appears in the combined balance, too.
    change = -_exchange(actual, gain, force).sum(axis=1)
    work = mean*np.diff(prescribed, axis=0)
    ledger = candidate["energy"]
    for i, (row, step) in enumerate(zip(ledger["intervals"], candidate["history"])):
        q = float(heat[i].sum())
        shift = float(work[i].sum()-sum(step["normal_work_J"]))
        row.update(work_J=row["work_J"]+shift, coupling_change_J=float(change[i]),
                   reversible_heat_J=q, deposited_J=row["deposited_J"]-q,
                   conversion_error_J=row["conversion_error_J"]+q,
                   imbalance_J=float(row["imbalance_J"]+shift-change[i]))
        step.update(external_normal_work_J=work[i].tolist(), reversible_heat_J=heat[i].tolist())
    rows = ledger["intervals"]
    peak = max(range(len(rows)), key=lambda i: abs(rows[i]["imbalance_J"]))
    ledger.update(total={k: fsum(row[k] for row in rows) for k in rows[0]},
                  peak_interval=peak, peak_abs_imbalance_J=abs(rows[peak]["imbalance_J"]))
    return dict(status=status, max_abs_residual_K=errors, residual_K=residual.tolist(),
                closure_m=closure.tolist(), residual_m=(residual @ gain.T).tolist(),
                replay=candidate)
