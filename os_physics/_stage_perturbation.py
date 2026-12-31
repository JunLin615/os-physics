"""Local continuous response about one sampled carriage state."""

import numpy as np
from scipy.linalg import expm

from .stage_stack import _numbers, _spec


def response(spec, state, size, rates, increments, describe, centres, mass):
    """Central differences on the same physical RHS used by the time marcher."""
    _spec(spec, {"drives"}, {"difference_scale"}, "perturbation")
    scale = float(_numbers(spec.get("difference_scale",1.), (), "difference_scale"))
    if scale <= 0 or not isinstance(spec["drives"], list) or not spec["drives"]:
        raise ValueError("give positive difference_scale and nonempty perturbation drives")
    baseline = rates(state)
    width = len(state)
    matrix = np.zeros((width,width))
    mismatch = np.zeros(width)
    for i, h in enumerate(increments*scale):
        if not h:
            continue
        plus, minus = state.copy(), state.copy()
        plus[i] += h
        minus[i] -= h
        if not minus[i] < state[i] < plus[i]:
            raise ValueError("unresolved perturbation increment")
        a, b = rates(plus), rates(minus)
        matrix[:,i] = (a-b)/(plus[i]-minus[i])
        # A large mismatch suggests local switching or cancellation.
        change = np.abs(a-baseline)+np.abs(b-baseline)
        ratio = np.abs((a-baseline)+(b-baseline))/(change+64*np.spacing(np.maximum(1.,abs(baseline))))
        mismatch[i] = np.max(ratio[increments>0])
    results = []
    for drive in spec["drives"]:
        _spec(drive, set(), {"frequency_Hz","times_s","load_N_Nm","base_m_s2",
                             "angular_rad_s2","pivot_m","stage_W"}, "perturbation drive")
        forces = _numbers(drive.get("load_N_Nm",np.zeros((size//6,6))),
                          (size//6,6),"load_N_Nm").ravel()
        base = _numbers(drive.get("base_m_s2",[0.]*3),(3,),"base_m_s2")
        angular = _numbers(drive.get("angular_rad_s2",[0.]*3),(3,),"angular_rad_s2")
        pivot = _numbers(drive.get("pivot_m",[0.]*3),(3,),"pivot_m")
        support = np.column_stack((base+np.cross(angular,centres-pivot),
                                   np.broadcast_to(angular,centres.shape))).ravel()
        forces -= mass @ support
        power = float(_numbers(drive.get("stage_W",0.), (), "stage_W"))
        # Apply loads before the held-brake reaction solve. Use a symmetric
        # directional derivative so the input can also perturb brake heating.
        peak = np.max(abs(forces))
        epsilon = 1e-4*scale/(peak if peak else 1.)
        input_rate = (rates(state,epsilon*forces)-rates(state,-epsilon*forces))/(2*epsilon)
        if power:
            input_rate += power*(rates(state,heat=1.)-baseline)
        item = {}
        if "frequency_Hz" in drive:
            f = float(_numbers(drive["frequency_Hz"],(),"frequency_Hz"))
            if f <= 0:
                raise ValueError("use positive perturbation frequency_Hz")
            omega = 2*np.pi*f
            operator = 1j*omega*np.eye(width)-matrix
            try:
                phasor = np.linalg.solve(operator,input_rate)
            except np.linalg.LinAlgError as error:
                raise ValueError("unresolved perturbation resonance") from error
            acceleration = support-omega**2*phasor[:size]
            item.update(frequency_Hz=f,real=describe(phasor.real,acceleration.real),
                        imag=describe(phasor.imag,acceleration.imag))
        if "times_s" in drive:
            times = _numbers(drive["times_s"],(len(drive["times_s"]),),"times_s")
            if not len(times) or min(times)<0 or np.any(np.diff(times)<=0):
                raise ValueError("give increasing nonnegative perturbation times_s")
            augmented = np.zeros((width+1,width+1))
            augmented[:width,:width] = matrix
            augmented[:width,-1] = input_rate
            item["step"] = []
            for time in times:
                delta = expm(time*augmented)[:width,-1]
                acceleration = support+(matrix @ delta+input_rate)[size:2*size]
                item["step"].append(dict(time_s=float(time), **describe(delta,acceleration)))
        if not item:
            raise ValueError("give frequency_Hz or times_s for perturbation")
        results.append(item)
    return dict(drives=results, difference_scale=scale,
                slope_mismatch=mismatch.tolist(), state_size=width)
