"""Check truncated solid base sweeps against direct dynamic stiffness."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

from .frame import _array
from .solid_modes import _system


def _fields(u, base, w):
    xyz = u.reshape(len(w), -1, 3)
    acceleration = base - w[:, None, None]**2 * xyz
    return dict(relative_real_m=xyz.real.tolist(), relative_imag_m=xyz.imag.tolist(),
                absolute_accel_real_m_s2=acceleration.real.tolist(),
                absolute_accel_imag_m_s2=acceleration.imag.tolist())


def sweep(structure, source, drive_Hz, base_m_s2, mass_per_s, stiffness_s, counts):
    """Rayleigh damping on relative motion, all positive-frequency modes available."""
    if not isinstance(source, str) or not source.strip():
        raise ValueError("name the model and load source")
    a, b = _array([mass_per_s, stiffness_s], (2,), "Rayleigh coefficients")
    if min(a, b) < 0:
        raise ValueError("Rayleigh coefficients must be nonnegative")
    base = _array(base_m_s2, (3,), "base_m_s2")
    frequencies = np.asarray(drive_Hz, float)
    if (frequencies.ndim != 1 or not frequencies.size or (frequencies < 0).any()
            or not np.isfinite(frequencies).all()):
        raise ValueError("drive_Hz needs finite nonnegative frequencies")
    free, k, m, mass, total = _system(**structure)
    if not counts or any(type(i) is not int or not 1 <= i <= len(free) for i in counts):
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
        if count < len(free) and np.isclose(w2[count-1], w2[count], rtol=1e-10, atol=0):
            raise ValueError(f"{count} splits a repeated mode, include the full cluster")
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", type=Path)
    args = parser.parse_args()
    try:
        data = json.loads(args.study.read_text(encoding="utf8"))
        print(json.dumps(sweep(**data), allow_nan=False))
    except (ValueError, TypeError, KeyError, IndexError, ArithmeticError,
            RuntimeError, OSError, AttributeError, np.linalg.LinAlgError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
