"""Thermally scheduled linear assemblies in scalar translation coordinates."""
import numpy as np
from scipy.linalg import eigh

from . import thermal


def _array(x, shape, name):
    a = np.asarray(x, dtype=float)
    if a.shape != shape or not np.isfinite(a).all():
        raise ValueError(f"provide finite {name} with shape {shape}")
    return a


def _law(value, temperature):
    if isinstance(value, dict):
        if set(value) != {"K", "values"}:
            raise ValueError("give K and values for a temperature law")
        n = len(value["K"])
        t = _array(value["K"], (n,), "K")
        y = _array(value["values"], (n,), "values")
        if (n < 2 or t[0] <= 0 or np.any(np.diff(t) <= 0) or np.any(y < 0)
                or not t[0] <= temperature <= t[-1]):
            raise ValueError("require nonnegative table spanning temperature without extrapolation")
        return np.interp(temperature, t, y)
    if type(value) not in (int, float) or not 0 <= value < np.inf:
        raise ValueError("require finite nonnegative stiffness and damping")
    return value


def _operators(M, B, elements, T):
    k = np.array([_law(e["stiffness_N_m"], T[e["node"]]) for e in elements])
    c = np.array([_law(e.get("damping_N_s_m", 0.), T[e["node"]]) for e in elements])
    K, C = (B.T @ (d[:, None]*B) for d in (k, c))
    w2, modes = eigh(K, M)
    if w2[0] <= len(M)*np.finfo(float).eps*w2[-1]:
        raise ValueError("unresolved or unrestrained mode, check supports and scaling")
    state = dict(temperature_K=T.tolist(), frequency_Hz=(np.sqrt(w2)/(2*np.pi)).tolist(),
                 mass_normalized_modes=modes.T.tolist(), modal_damping_per_s=(modes.T @ C @ modes).tolist(),
                 stiffness_N_m=k.tolist(), damping_N_s_m=c.tolist())
    return K, C, c, state


def _complex(name, unit, a):
    return {name+"_real_"+unit: a.real.tolist(), name+"_imag_"+unit: a.imag.tolist()}


def solve(*, frame, positions_m, axes, mass_kg, elements, network, times_s,
          harmonic=None, transient=None, pivot_m=(0., 0., 0.)):
    """Each element sees one thermal node. A row trace maps motion to extension."""
    if not isinstance(frame, str) or not frame.strip() or (harmonic is None) == (transient is None):
        raise ValueError("give frame and exactly one harmonic or transient drive")
    n = len(positions_m)
    t = _array(times_s, (len(times_s),), "times_s")
    if not n or len(t) < 2 or t[0] != 0 or np.any(np.diff(t) <= 0):
        raise ValueError("use translation coordinates and increasing times_s from zero")
    r = _array(positions_m, (n, 3), "positions_m") - _array(pivot_m, (3,), "pivot_m")
    axes = _array(axes, (n, 3), "axes")
    if not np.allclose(np.linalg.norm(axes, axis=1), 1., rtol=0, atol=1e-10):
        raise ValueError("give unit translation axes")
    rotation = np.cross(r, axes)
    M = _array(mass_kg, (n, n), "mass_kg")
    if not np.array_equal(M, M.T) or np.linalg.eigvalsh(M)[0] <= 0:
        raise ValueError("require symmetric positive definite mass_kg")
    if (not {"initial_K", "power_W", "capacity_J_K"} <= set(network)
            or set(network)-{"initial_K", "power_W", "capacity_J_K", "links", "fixed_K",
                             "convection", "radiation", "extra_power_W"}):
        raise ValueError("give a lumped thermal network with initial_K, power_W and capacity_J_K")
    h = len(network["initial_K"])
    T = _array(network["initial_K"], (h,), "initial_K")
    if not h or min(T) <= 0:
        raise ValueError("give positive initial_K")
    extra = _array(network.get("extra_power_W", np.zeros((len(t)-1, h))),
                   (len(t)-1, h), "extra_power_W")
    deposit = np.zeros((h, len(elements)))
    for j, e in enumerate(elements):
        if (set(e)-{"damping_N_s_m", "heat_fractions"} != {"trace", "node", "stiffness_N_m"}
                or type(e["node"]) is not int or not 0 <= e["node"] < h):
            raise ValueError("give trace, node and stiffness_N_m per element")
        deposit[e["node"], j] = 1.
        if "heat_fractions" in e:
            share = _array(e["heat_fractions"], (h,), "heat_fractions")
            if min(share) < 0 or sum(share) > 1:
                raise ValueError("use nonnegative heat_fractions totaling at most one")
            deposit[:, j] = share
    B = _array([e["trace"] for e in elements], (len(elements), n), "trace")
    drive = dict(transient if harmonic is None else harmonic)
    size = (len(t),) if harmonic is None else ()

    def excitation(suffix):
        def read(name, d):
            return _array(drive.pop(name+suffix, np.zeros(size+(d,))), size+(d,), name+suffix)
        base = read("base_m_s2", 3) @ axes.T + read("angular_rad_s2", 3) @ rotation.T
        return read("loads_N", n)-base @ M, base

    f, base = excitation("")
    if harmonic is not None:
        fi, bi = excitation("_imag")
        f, base = f+1j*fi, base+1j*bi
        hz = drive.pop("frequency_Hz", None)
        if type(hz) not in (int, float) or not 0 < hz < np.inf:
            raise ValueError("give positive frequency_Hz")
        w = 2*np.pi*hz
    else:
        shift, speed = np.zeros(n), np.zeros(n)
        u = _array(drive.pop("initial_m", np.zeros(n)), (n,), "initial_m")
        v = _array(drive.pop("initial_m_s", np.zeros(n)), (n,), "initial_m_s")
    if drive:
        raise ValueError(f"unknown drive inputs {sorted(drive)}")

    K, C, c, state = _operators(M, B, elements, T)
    states, steps = [], []
    for i, time in enumerate(t):
        state.update(time_s=float(time))
        states.append(state)
        if harmonic is not None:
            D = K-w*w*M+1j*w*C
            if np.linalg.svd(D, compute_uv=False)[-1] <= n*np.finfo(float).eps*(
                    np.linalg.norm(K)+w*w*np.linalg.norm(M)+w*np.linalg.norm(C)):
                raise ValueError("unresolved harmonic response near resonance")
            u = np.linalg.solve(D, f)
            v = 1j*w*u
            loss = .5*c*abs(B @ v)**2
            state.update(**_complex("relative", "m", u), **_complex("inertial", "m", u-base/w**2),
                         **_complex("absolute_accel", "m_s2", base-w*w*u),
                         input_W=float(.5*np.vdot(v, f).real), loss_W=loss.tolist(),
                         residual_N=float(np.max(abs(D @ u-f))))
        else:
            a = np.linalg.solve(M, f[i]-K @ u-C @ v)
            state.update(relative_m=u.tolist(), inertial_m=(shift+u).tolist(), velocity_m_s=v.tolist(),
                         absolute_accel_m_s2=(a+base[i]).tolist(),
                         energy_J=float(.5*(v @ M @ v+u @ K @ u)))
        if i == len(t)-1:
            break
        dt = float(t[i+1]-time)
        step = dict(times_s=[float(time), float(t[i+1])])
        if harmonic is None:
            # Implicit midpoint with left-state operators. The velocity midpoint
            # gives the exact discrete work and damping integral for this step.
            force = (f[i]+f[i+1])/2
            mid = np.linalg.solve(M+dt/2*C+dt**2/4*K, M @ v+dt/2*(force-K @ u))
            loss = c*(B @ mid)**2
            u, v = u+dt*mid, 2*mid-v
            shift += dt*speed+dt**2*(2*base[i]+base[i+1])/6
            speed += dt*(base[i]+base[i+1])/2
            step["drive_J"] = float(dt*force @ mid)
        heat = deposit @ loss
        balance = thermal.solve(**dict(network, times_s=[0., dt], initial_K=T.tolist(),
                                       extra_power_W=[(extra[i]+heat).tolist()]))
        T = np.array(balance["temperature_K"])
        old = K
        K, C, c, state = _operators(M, B, elements, T)
        step.update(loss_J=(dt*loss).tolist(), deposited_J=(dt*heat).tolist(),
                    external_loss_J=float(dt*(1-deposit.sum(axis=0)) @ loss), thermal=balance["intervals"][0])
        if harmonic is None:
            step["stiffness_work_J"] = float(.5*u @ (K-old) @ u)
        steps.append(step)
    return dict(frame=frame, states=states, steps=steps)
