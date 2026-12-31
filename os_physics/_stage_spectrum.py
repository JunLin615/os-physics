"""Small-signal modes and harmonic response on the sampled carriage branch."""

import numpy as np
from scipy.linalg import eigh, null_space

from .stage_stack import _numbers, _spec


def solve(spec, M, K, C, rows, probes, centres, cuts=None):
    _spec(spec, set(), {"drives"}, "motion spectrum")
    size = len(M)
    basis = np.eye(size) if rows is None else null_space(rows)
    if not basis.shape[1]:
        raise ValueError("all carriage perturbations constrained")
    m, k, c = [basis.T @ matrix @ basis for matrix in (M,K,C)]
    w2, modes = eigh(k,m)
    tolerance = np.max(abs(w2))*len(m)*np.finfo(float).eps
    if w2.min() < -tolerance:
        raise ValueError("indefinite sampled stage stiffness")
    w = np.sqrt(np.maximum(0.,w2))
    shape = basis @ modes
    result = dict(frequency_Hz=(w/(2*np.pi)).tolist(),
                  unresolved=np.flatnonzero(w2<=tolerance).tolist(),
                  modes=shape.T.reshape(len(w),-1,6).tolist(),
                  damping_per_s=(modes.T @ c @ modes).tolist(), harmonic=[])

    def sections(u,acceleration):
        return dict(beams={name:dict(sections=read(u,acceleration)["sections"])
                           for name,read in cuts.items()})

    if cuts:
        # The eigenvectors are mass-normalized, undamped and relative to a
        # stationary base. Do not assign a vibration load to unresolved modes.
        result["mode_sections"] = [
            sections(u,-value*u) if value>tolerance else None
            for value,u in zip(w2,shape.T,strict=True)]
    for drive in spec.get("drives", []):
        _spec(drive, {"frequency_Hz"}, {"real_N_Nm","imag_N_Nm","base_m_s2","angular_rad_s2","pivot_m"}, "stage drive")
        frequency = float(_numbers(drive["frequency_Hz"], (), "frequency_Hz"))
        if frequency <= 0:
            raise ValueError("positive stage drive frequency required")
        omega = 2*np.pi*frequency
        loads = np.zeros(size, complex)
        for key, component in [("real_N_Nm",1.), ("imag_N_Nm",1j)]:
            if key in drive:
                loads += component*_numbers(drive[key],(size//6,6),key).ravel()
        base = _numbers(drive.get("base_m_s2",[0.]*3),(3,),"base_m_s2")
        angular = _numbers(drive.get("angular_rad_s2",[0.]*3),(3,),"angular_rad_s2")
        pivot = _numbers(drive.get("pivot_m",[0.]*3),(3,),"pivot_m")
        support = np.column_stack((base+np.cross(angular,centres-pivot),
                                   np.broadcast_to(angular,centres.shape))).ravel()
        loads -= M @ support
        rhs = basis.T @ loads
        dynamic = k-omega**2*m+1j*omega*c
        scale = np.linalg.norm(k)+omega**2*np.linalg.norm(m)+omega*np.linalg.norm(c)
        if np.linalg.svd(dynamic,compute_uv=False)[-1] <= len(m)*np.finfo(float).eps*scale:
            raise ValueError("unresolved stage harmonic resonance")
        reduced = np.linalg.solve(dynamic,rhs)
        u = basis @ reduced
        absolute = support-omega**2*u
        power = .5*np.vdot(loads,1j*omega*u).real
        loss = .5*omega**2*np.vdot(reduced,c @ reduced).real
        result["harmonic"].append(dict(
            frequency_Hz=frequency, input_W=float(power), loss_W=float(loss),
            real_m_rad=u.real.reshape(-1,6).tolist(), imag_m_rad=u.imag.reshape(-1,6).tolist(),
            absolute_real_m_s2_rad_s2=absolute.real.reshape(-1,6).tolist(),
            absolute_imag_m_s2_rad_s2=absolute.imag.reshape(-1,6).tolist(),
            probes={key:dict(absolute_real_m_s2=(J @ absolute.real).tolist(),
                             absolute_imag_m_s2=(J @ absolute.imag).tolist(),
                             real_m=(J @ u.real).tolist(),imag_m=(J @ u.imag).tolist())
                    for key,J in probes.items()}))
        if cuts:
            # The real part includes the prescribed support acceleration.
            result["harmonic"][-1].update(real=sections(u.real,absolute.real),
                                          imag=sections(u.imag,absolute.imag))
    return result
