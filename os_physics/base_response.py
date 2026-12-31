"""Sweep solid base frequencies or integrate a piecewise linear acceleration history."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh, expm, norm as vector_norm

from scipy.sparse import diags
from scipy.sparse.linalg import splu

from . import _sparse
from ._base_stress import CellStress, HarmonicStress
from ._nodal_history import HarmonicLoads, NodalLoads, reactions
from .frame import _array, _indices
from .solid_modes import _check_count, _harmonic_drive, _partition_system


def _fields(u, base, w):
    xyz = u.reshape(len(w), -1, 3)
    acceleration = base - w[:, None, None]**2 * xyz
    return dict(relative_real_m=xyz.real.tolist(), relative_imag_m=xyz.imag.tolist(),
                absolute_accel_real_m_s2=acceleration.real.tolist(),
                absolute_accel_imag_m_s2=acceleration.imag.tolist())


def _settings(source, mass_per_s, stiffness_s):
    if not isinstance(source, str) or not source.strip():
        raise ValueError("name the model and load source")
    a, b = _array([mass_per_s, stiffness_s], (2,), "Rayleigh coefficients")
    if min(a, b) < 0:
        raise ValueError("Rayleigh coefficients must be nonnegative")
    return a, b


def _base_fields(base, base_imag_m_s2):
    fields = dict(base_m_s2=base.real.tolist())
    if base_imag_m_s2 is not None:
        fields["base_imag_m_s2"] = base.imag.tolist()
    return fields


def _harmonic_solution(operator, k, m, wi, frequency, force):
    # Scale by the uncancelled diagonal, including at a resonance.
    scale = 1/np.sqrt(k.diagonal() + wi*wi*m.diagonal())
    d = diags(scale)
    try:
        lu = splu((d @ operator @ d).tocsc())
    except RuntimeError as exc:
        raise ValueError(f"singular response at {frequency} Hz, check damping") from exc
    if np.min(abs(lu.U.diagonal())) <= len(scale)*np.finfo(float).eps:
        raise ValueError(f"ill-conditioned response at {frequency} Hz, check resonance")
    if force.ndim == 2:
        scale = scale[:, None]
    u = scale * lu.solve(scale*force)
    if not np.isfinite(u).all():
        raise ValueError(f"nonfinite response at {frequency} Hz")
    return u


def _check_undamped_response(operator, m, u, wi, frequency):
    """Test the response direction for a nearby pole without a modal solve."""
    scale = max(np.max(abs(u.real)), np.max(abs(u.imag)))
    if not scale or not wi:
        return
    x = u.real/scale + 1j*(u.imag/scale)
    # In mass-normalized coordinates, the generalized residual divided by
    # the mode norm bounds the distance to the nearest squared frequency.
    # For each P1 tetrahedron M >= diag(M)/2, also after assembly and
    # restriction. Thus we can bound the dual norm without solving with M.
    residual = vector_norm((operator @ x)/np.sqrt(.5*m.diagonal()))
    norm = np.sqrt(np.vdot(x, m @ x).real)
    if residual <= 1e-12*wi*wi*norm:
        raise ValueError(f"undamped resonance near {frequency} Hz, check damping")


def sparse_sweep(structure, source, drive_Hz, base_m_s2, mass_per_s, stiffness_s, observe,
                 *, base_imag_m_s2=None, nodal_loads=None, support_nodes=None, stress_cells=None):
    """Direct complex sparse sweep with only selected nodes retained."""
    a, b = _settings(source, mass_per_s, stiffness_s)
    frequencies, base = _harmonic_drive(drive_Hz, base_m_s2, base_imag_m_s2)
    n = len(structure["nodes_m"])
    ids = _indices(observe, n, "observe")
    if not len(ids) or len(np.unique(ids)) != len(ids):
        raise ValueError("observe requires unique node indices")
    free, k, m, K, mass, total = _partition_system(dense=False, **structure)
    # Check support stability even when every drive frequency is nonzero.
    _sparse.factor(k, "check fixed DOFs, rigid motion and mesh conditioning")
    force = -(mass @ np.tile(base, n))[free]
    extra = {}
    loads = None
    if nodal_loads is not None:
        loads = HarmonicLoads(nodal_loads, frequencies, n, free)
        force = force.astype(complex)
        loads.add(0, force)
        extra["nodal_loads"] = loads.record()
    support = reactions(support_nodes, structure["nodes_m"], free, K, mass, loads)
    del K
    w = 2*np.pi*frequencies
    stress = HarmonicStress(structure, stress_cells) if stress_cells is not None else None
    selected = np.empty((len(w), len(ids), 3), complex)
    displacement = np.zeros(3*n, complex)
    errors = []
    for i, wi in enumerate(w):
        operator = (1 + 1j*wi*b)*k + (-wi*wi + 1j*wi*a)*m
        u = _harmonic_solution(operator, k, m, wi, frequencies[i], force)
        if not (a or b):
            _check_undamped_response(operator, m, u, wi, frequencies[i])
        if support is not None:
            support.append(0, base, u, 1j*wi*u, -wi*wi*u, a, b)
        displacement[free] = u
        if stress is not None:
            stress.append(displacement)
        selected[i] = displacement.reshape(n, 3)[ids]
        errors.append(float(np.max(abs(operator @ u - force))))
    direct = _fields(selected, base, w)
    if stress is not None:
        direct["cell_stress"] = stress.phasors(frequencies)
    if support is not None:
        direct.update(support.phasors())
    return dict(frame=structure["frame"], source=source, mass_kg=total,
                drive_Hz=frequencies.tolist(), **_base_fields(base, base_imag_m_s2),
                mass_per_s=float(a), stiffness_s=float(b), observe=ids.tolist(),
                free_dofs=len(free), stiffness_nnz=k.nnz, mass_nnz=m.nnz,
                max_residual_N=errors, direct=direct, **extra)


def sweep(structure, source, drive_Hz, base_m_s2, mass_per_s, stiffness_s, counts,
          *, base_imag_m_s2=None, nodal_loads=None, support_nodes=None, stress_cells=None):
    """Rayleigh damping on relative motion, all positive-frequency modes available."""
    a, b = _settings(source, mass_per_s, stiffness_s)
    frequencies, base = _harmonic_drive(drive_Hz, base_m_s2, base_imag_m_s2)
    free, k, m, K, M, total = _partition_system(dense=True, **structure)
    mass = M.toarray()
    if not counts:
        raise ValueError("counts must contain positive integers up to the free DOF count")
    w2, modes = eigh(k, m)
    if w2[0] <= 0:
        raise ValueError("nonpositive eigenvalue, check constraints")
    w = 2*np.pi*frequencies
    if not (a or b) and np.isclose(w2, w[:, None]**2, rtol=1e-12, atol=0).any():
        raise ValueError("undamped resonance in full system")
    rigid = np.tile(np.eye(3), (len(mass)//3, 1))
    influence = mass[free] @ rigid
    force = -influence @ base
    extra = {}
    loads = None
    if nodal_loads is not None:
        loads = HarmonicLoads(nodal_loads, frequencies, len(mass)//3, free)
        force = force.astype(complex)
        loads.add(0, force)
        extra["nodal_loads"] = loads.record()

    def fields(displacements, truncated=False):
        result = _fields(displacements, base, w)
        if stress_cells is not None:
            stress = HarmonicStress(structure, stress_cells)
            for row in displacements:
                stress.append(row)
            result["cell_stress"] = stress.phasors(frequencies)
        support = reactions(support_nodes, structure["nodes_m"], free, K, M, loads, truncated)
        if support is not None:
            for wi, row in zip(w, displacements):
                u = row[free]
                support.append(0, base, u, 1j*wi*u, -wi*wi*u, a, b)
            result.update(support.phasors())
        return result

    direct = np.zeros((len(w), len(mass)), complex)
    damping = a*m + b*k
    for i, wi in enumerate(w):
        direct[i, free] = np.linalg.solve(k - wi*wi*m + 1j*wi*damping, force)
    participation = modes.T @ influence
    dynamic = w2 - w[:, None]**2 + 1j*w[:, None]*(a + b*w2)
    modal_force = -(participation @ base)
    if loads is not None:
        modal_force = modal_force + loads.project(modes)[0]
    amplitudes = modal_force / dynamic
    runs = []
    for count in counts:
        _check_count(count, w2)
        u = np.zeros_like(direct)
        u[:, free] = amplitudes[:, :count] @ modes[:, :count].T
        peak = np.max(abs(u - direct), axis=1)
        runs.append(dict(count=count, max_error_m=peak.tolist(),
                         max_accel_error_m_s2=(peak*w*w).tolist(),
                         retained_mass_kg=(participation[:count]**2).sum(axis=0).tolist(),
                         **fields(u, count < len(free))))
    return dict(frame=structure["frame"], source=source, mass_kg=total,
                drive_Hz=frequencies.tolist(), **_base_fields(base, base_imag_m_s2),
                mass_per_s=float(a), stiffness_s=float(b),
                frequency_Hz=(np.sqrt(w2)/(2*np.pi)).tolist(),
                damping_ratio=((a + b*w2)/(2*np.sqrt(w2))).tolist(),
                available_mass_kg=(participation**2).sum(axis=0).tolist(),
                direct=fields(direct), truncations=runs, **extra)


def _history_drive(times_s, base_m_s2, acceleration_logs, nodal_loads):
    """Merge all calibrated breakpoints before either dynamics integrator."""
    if nodal_loads is not None and base_m_s2 is None and acceleration_logs is None:
        base_m_s2 = np.zeros((np.size(times_s), 3))
    if (acceleration_logs is None) == (base_m_s2 is None):
        raise ValueError("choose exactly one of acceleration_logs and base_m_s2")
    extra = {}
    if acceleration_logs is not None:
        from .sensor_log import acceleration_drive
        info = acceleration_drive(times_s, acceleration_logs, 3)
        times_s = info.pop("times_s")
        base_m_s2 = info.pop("support_m_s2")
        for name, record in info["logs"].items():
            record["pattern"] = np.asarray(acceleration_logs[name]["pattern"], float).tolist()
        extra["acquisition"] = info
    t = np.asarray(times_s, float)
    if (t.ndim != 1 or len(t) < 2 or t[0] != 0 or not np.isfinite(t).all()
            or np.any(np.diff(t) <= 0)):
        raise ValueError("times_s must start at zero and increase strictly")
    base = _array(base_m_s2, (len(t), 3), "base_m_s2")
    return t, base, extra


def history(structure, source, times_s, base_m_s2=None, mass_per_s=None, stiffness_s=None,
            count=None, *, acceleration_logs=None, relative_probes=None, density_groups=None,
            stress_cells=None, nodal_loads=None, support_nodes=None):
    """Modal response from rest to linear nodal force and base acceleration ramps."""
    a, b = _settings(source, mass_per_s, stiffness_s)
    t, base, extra = _history_drive(times_s, base_m_s2, acceleration_logs, nodal_loads)
    free, k, m, K, M, total = _partition_system(dense=True, **structure)
    mass = M.toarray()
    stress = CellStress(structure, stress_cells) if stress_cells is not None else None
    w2, modes = eigh(k, m)
    if w2[0] <= 0:
        raise ValueError("nonpositive eigenvalue, check constraints")
    if count is None:
        count = len(free)
    _check_count(count, w2)
    omitted = w2[count:]
    w2 = w2[:count]
    phi = np.zeros((len(mass), count))
    phi[free] = modes[:, :count]
    participation = phi.T @ mass @ np.tile(np.eye(3), (len(mass)//3, 1))
    force = -base @ participation.T
    loads = None
    if nodal_loads is not None:
        loads = NodalLoads(nodal_loads, times_s, t, len(mass)//3, free)
        force += loads.project(modes[:, :count])
        extra["nodal_loads"] = loads.record()
    decay = a + b*w2
    q = np.zeros_like(force)
    v = np.zeros_like(force)
    for j in range(count):
        # Augment displacement and velocity with forcing and its constant slope.
        operator = np.array([[0, 1, 0, 0], [-w2[j], -decay[j], 1, 0],
                             [0, 0, 0, 1], [0, 0, 0, 0]])
        last = None
        for i, dt in enumerate(np.diff(t)):
            if dt != last:
                step = expm(operator*dt)[:2]
                last = dt
            slope = (force[i+1, j] - force[i, j])/dt
            q[i+1, j], v[i+1, j] = step @ [q[i, j], v[i, j], force[i, j], slope]
    acc = force - decay*v - w2*q
    group_data = None
    if density_groups is not None:
        from .base_probe_vector import group_inputs, group_results
        group_data = group_inputs(density_groups, relative_probes)
    if relative_probes is not None:
        from functools import cache
        from .base_probes import evaluate

        @cache
        def tail():
            # Eigensystem is already available. Only form discarded
            # modal forces if a covered probe requests an error bound.
            vectors = modes[:, count:]
            rigid = np.tile(np.eye(3), (len(mass)//3, 1))
            forcing = -base @ (vectors.T @ (mass[free] @ rigid)).T
            if nodal_loads is not None:
                forcing += loads.project(vectors)
            return omitted, a+b*omitted, forcing, free, vectors

        extra["relative_probes"] = evaluate(relative_probes, structure, t, force, q, v,
                                             w2, decay, phi, tail, group_data)
        if group_data is not None:
            extra["density_groups"] = group_results(density_groups, group_data, relative_probes)

    def xyz(values):
        return (values @ phi.T).reshape(len(t), -1, 3)

    support = reactions(support_nodes, structure["nodes_m"], free, K, M, loads, bool(len(omitted)))
    if support is not None:
        basis = modes[:, :count]
        for i, excitation in enumerate(base):
            support.append(i, excitation, basis @ q[i], basis @ v[i], basis @ acc[i], a, b)
        extra["support_reactions"] = support.result
    relative = xyz(q)
    if stress is not None:
        for state in relative:
            stress.append(state.ravel())
        extra["cell_stress"] = stress.result(t)
    return dict(frame=structure["frame"], source=source, mass_kg=total,
                mass_per_s=float(a), stiffness_s=float(b), count=count,
                times_s=t.tolist(), base_m_s2=base.tolist(),
                frequency_Hz=(np.sqrt(w2)/(2*np.pi)).tolist(),
                relative_m=relative.tolist(), relative_velocity_m_s=xyz(v).tolist(),
                absolute_accel_m_s2=(base[:, None] + xyz(acc)).tolist(),
                relative_kinetic_J=(.5*np.sum(v*v, axis=1)).tolist(),
                strain_J=(.5*np.sum(w2*q*q, axis=1)).tolist(), **extra)


def sparse_history(structure, source, times_s, base_m_s2=None, mass_per_s=None, stiffness_s=None,
                   observe=None, *, acceleration_logs=None, stress_cells=None, nodal_loads=None, support_nodes=None):
    """Average-acceleration Newmark in relative coordinates, starting at rest."""
    a, b = _settings(source, mass_per_s, stiffness_s)
    t, base, extra = _history_drive(times_s, base_m_s2, acceleration_logs, nodal_loads)
    n = len(structure["nodes_m"])
    ids = _indices(observe, n, "observe")
    if not len(ids) or len(np.unique(ids)) != len(ids):
        raise ValueError("observe requires unique node indices")
    free, k, m, K, mass, total = _partition_system(dense=False, **structure)
    _sparse.factor(k, "check fixed DOFs, rigid motion and mesh conditioning")
    stress = CellStress(structure, stress_cells) if stress_cells is not None else None
    c = a*m + b*k
    influence = -(mass @ np.tile(np.eye(3), (n, 1)))[free]
    force = influence @ base[0]
    loads = None
    if nodal_loads is not None:
        loads = NodalLoads(nodal_loads, times_s, t, n, free)
        loads.add(0, force)
        extra["nodal_loads"] = loads.record()
    support = reactions(support_nodes, structure["nodes_m"], free, K, mass, loads)
    del K
    if support is not None:
        extra["support_reactions"] = support.result
    u = np.zeros(len(free))
    v = np.zeros_like(u)
    acc = _sparse.factor(m, "check mass conditioning")(force)
    scratch = np.zeros(3*n)

    def sample(field, recover=None):
        scratch[free] = field
        if recover is not None:
            recover.append(scratch)
        return scratch.reshape(n, 3)[ids]

    out = {key: [] for key in ("relative_m", "relative_velocity_m_s", "absolute_accel_m_s2",
                               "relative_kinetic_J", "strain_J", "work_J", "dissipated_J",
                               "imbalance_J", "max_residual_N")}
    work = dissipation = 0.
    last = None
    factorizations = 0
    for i, excitation in enumerate(base):
        if i:
            dt = t[i] - t[i-1]
            if dt != last:
                step = _sparse.factor(m + .5*dt*c + .25*dt**2*k, "check dynamic conditioning")
                last = dt
                factorizations += 1
            trial_v = v + .5*dt*acc
            trial_u = u + dt*v + .25*dt**2*acc
            new_force = influence @ excitation
            if nodal_loads is not None:
                loads.add(i, new_force)
            acc = step(new_force - c @ trial_v - k @ trial_u)
            new_v = trial_v + .5*dt*acc
            mean_v = .5*(v + new_v)
            work += .5*dt*(force + new_force) @ mean_v
            dissipation += dt*mean_v @ (c @ mean_v)
            u += dt*mean_v
            v, force = new_v, new_force
        if support is not None:
            support.append(i, excitation, u, v, acc, a, b)
        ku = k @ u
        kinetic = .5*v @ (m @ v)
        strain = .5*u @ ku
        residual = np.max(np.abs(m @ acc + c @ v + ku - force))
        if not np.isfinite([kinetic, strain, residual, work, dissipation]).all():
            raise ValueError("nonfinite dynamic state, check load and time scales")
        out["relative_m"].append(sample(u, stress).tolist())
        out["relative_velocity_m_s"].append(sample(v).tolist())
        out["absolute_accel_m_s2"].append((sample(acc) + excitation).tolist())
        out["relative_kinetic_J"].append(float(kinetic))
        out["strain_J"].append(float(strain))
        out["max_residual_N"].append(float(residual))
        out["work_J"].append(float(work))
        out["dissipated_J"].append(float(dissipation))
        out["imbalance_J"].append(float(work - dissipation - kinetic - strain))
    if stress is not None:
        extra["cell_stress"] = stress.result(t)
    return dict(frame=structure["frame"], source=source, mass_kg=total,
                mass_per_s=float(a), stiffness_s=float(b), observe=ids.tolist(),
                times_s=t.tolist(), base_m_s2=base.tolist(), free_dofs=len(free),
                step_factorizations=factorizations, integrator="newmark_average_acceleration", **out, **extra)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", type=Path)
    args = parser.parse_args()
    try:
        data = json.loads(args.study.read_text(encoding="utf8"))
        run = history if "times_s" in data else sweep
        if "observe" in data:
            run = sparse_history if "times_s" in data else sparse_sweep
        print(json.dumps(run(**data), allow_nan=False))
    except (ValueError, TypeError, KeyError, IndexError, ArithmeticError,
            RuntimeError, OSError, AttributeError, np.linalg.LinAlgError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
