"""Sweep solid base frequencies or integrate a piecewise linear acceleration history."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh, expm

from .frame import _array
from .solid_modes import _system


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


def _check_count(count, w2):
    if type(count) is not int or not 1 <= count <= len(w2):
        raise ValueError("use a positive mode count up to the free DOF count")
    if count < len(w2) and np.isclose(w2[count-1], w2[count], rtol=1e-10, atol=0):
        raise ValueError(f"{count} splits a repeated mode, include the full cluster")


def sweep(structure, source, drive_Hz, base_m_s2, mass_per_s, stiffness_s, counts):
    """Rayleigh damping on relative motion, all positive-frequency modes available."""
    a, b = _settings(source, mass_per_s, stiffness_s)
    base = _array(base_m_s2, (3,), "base_m_s2")
    frequencies = np.asarray(drive_Hz, float)
    if (frequencies.ndim != 1 or not frequencies.size or (frequencies < 0).any()
            or not np.isfinite(frequencies).all()):
        raise ValueError("drive_Hz needs finite nonnegative frequencies")
    free, k, m, mass, total = _system(**structure)
    if not counts:
        raise ValueError("counts must contain positive integers up to the free DOF count")
    w2, modes = eigh(k, m)
    if w2[0] <= 0:
        raise ValueError("nonpositive eigenvalue, check constraints")
    w = 2*np.pi*frequencies
    if not (a or b) and np.isclose(w2, w[:, None]**2, rtol=1e-12, atol=0).any():
        raise ValueError("undamped resonance in full system")
    rigid = np.tile(np.eye(3), (len(mass)//3, 1))
    loads = mass[free] @ rigid
    force = -loads @ base
    direct = np.zeros((len(w), len(mass)), complex)
    damping = a*m + b*k
    for i, wi in enumerate(w):
        direct[i, free] = np.linalg.solve(k - wi*wi*m + 1j*wi*damping, force)
    participation = modes.T @ loads
    dynamic = w2 - w[:, None]**2 + 1j*w[:, None]*(a + b*w2)
    amplitudes = -(participation @ base) / dynamic
    runs = []
    for count in counts:
        _check_count(count, w2)
        u = np.zeros_like(direct)
        u[:, free] = amplitudes[:, :count] @ modes[:, :count].T
        peak = np.max(abs(u - direct), axis=1)
        runs.append(dict(count=count, max_error_m=peak.tolist(),
                         max_accel_error_m_s2=(peak*w*w).tolist(),
                         retained_mass_kg=(participation[:count]**2).sum(axis=0).tolist(),
                         **_fields(u, base, w)))
    return dict(frame=structure["frame"], source=source, mass_kg=total,
                drive_Hz=frequencies.tolist(), base_m_s2=base.tolist(),
                mass_per_s=float(a), stiffness_s=float(b),
                frequency_Hz=(np.sqrt(w2)/(2*np.pi)).tolist(),
                damping_ratio=((a + b*w2)/(2*np.sqrt(w2))).tolist(),
                available_mass_kg=(participation**2).sum(axis=0).tolist(),
                direct=_fields(direct, base, w), truncations=runs)


def history(structure, source, times_s, base_m_s2, mass_per_s, stiffness_s, count=None):
    """Relative motion from rest under linearly interpolated xyz base acceleration."""
    a, b = _settings(source, mass_per_s, stiffness_s)
    t = np.asarray(times_s, float)
    if (t.ndim != 1 or len(t) < 2 or t[0] != 0 or not np.isfinite(t).all()
            or np.any(np.diff(t) <= 0)):
        raise ValueError("times_s must start at zero and increase strictly")
    base = _array(base_m_s2, (len(t), 3), "base_m_s2")
    free, k, m, mass, total = _system(**structure)
    w2, modes = eigh(k, m)
    if w2[0] <= 0:
        raise ValueError("nonpositive eigenvalue, check constraints")
    if count is None:
        count = len(free)
    _check_count(count, w2)
    w2 = w2[:count]
    phi = np.zeros((len(mass), count))
    phi[free] = modes[:, :count]
    participation = phi.T @ mass @ np.tile(np.eye(3), (len(mass)//3, 1))
    force = -base @ participation.T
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

    def xyz(values):
        return (values @ phi.T).reshape(len(t), -1, 3)

    return dict(frame=structure["frame"], source=source, mass_kg=total,
                mass_per_s=float(a), stiffness_s=float(b), count=count,
                times_s=t.tolist(), base_m_s2=base.tolist(),
                frequency_Hz=(np.sqrt(w2)/(2*np.pi)).tolist(),
                relative_m=xyz(q).tolist(), relative_velocity_m_s=xyz(v).tolist(),
                absolute_accel_m_s2=(base[:, None] + xyz(acc)).tolist(),
                relative_kinetic_J=(.5*np.sum(v*v, axis=1)).tolist(),
                strain_J=(.5*np.sum(w2*q*q, axis=1)).tolist())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", type=Path)
    args = parser.parse_args()
    try:
        data = json.loads(args.study.read_text(encoding="utf8"))
        run = history if "times_s" in data else sweep
        print(json.dumps(run(**data), allow_nan=False))
    except (ValueError, TypeError, KeyError, IndexError, ArithmeticError,
            RuntimeError, OSError, AttributeError, np.linalg.LinAlgError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
