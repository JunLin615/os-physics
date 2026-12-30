"""Independent thermal rods driving a common guided crosshead."""
import math

import numpy as np
from scipy.integrate import solve_ivp

from .axial_bank import Crosshead, _positive, _vector


def solve(*, source, offset_m, gap_m, area_m2, support_N_m, torsion_Nm_rad, length_m,
          E_Pa, alpha_per_K, conductivity_W_mK, capacity_J_m3K, stiffness_N_m3,
          background_W_m2K, slope_W_m2K_Pa, initial_K, bath_steps, times_s, cells,
          rtol=1e-8, max_step_s=None, event_resolution_s=None, overlap_modes_m=None,
          branch_ceiling_K=None, audit_balance=False):
    """One column per contact. Bath steps are [start_s, [temperatures_K]]."""
    gap = _vector(gap_m, "gap_m")
    area = _vector(area_m2, "area_m2")
    n = len(area)
    if not isinstance(source, str) or not source.strip():
        raise ValueError("describe the rods and support")
    if (len(gap) != n or min(gap) < 0 or min(area) <= 0
            or not all(map(_positive, (length_m, E_Pa, alpha_per_K, conductivity_W_mK,
                                      capacity_J_m3K, stiffness_N_m3, initial_K, rtol)))
            or not 1e-12 <= rtol <= .01 or type(cells) is not int or cells < 2
            or max_step_s is not None and not _positive(max_step_s)
            or not all(type(x) in (int, float) and 0 <= x < math.inf
                       for x in (background_W_m2K, slope_W_m2K_Pa))):
        raise ValueError("check geometry, material, heat law and integration settings")
    times = _vector(times_s, "times_s")
    if (times[0] or len(times) < 2 or min(np.diff(times)) <= 0
            or not isinstance(bath_steps, list)
            or not all(isinstance(x, list) and len(x) == 2 for x in bath_steps)):
        raise ValueError("give ascending times from zero and [start_s, temperatures_K] pairs")
    starts = _vector([x[0] for x in bath_steps], "start_s")
    baths = [_vector(x[1], "bath temperatures") for x in bath_steps]
    if (starts[0] or starts[-1] >= times[-1] or np.any(np.diff(starts) <= 0)
            or any(len(b) != n or min(b) <= 0 for b in baths)):
        raise ValueError("one positive bath per rod, increasing starts from zero before final output")

    stiffness = 1/(1/stiffness_N_m3+length_m/E_Pa)
    if type(audit_balance) is not bool:
        raise ValueError("audit_balance requires a boolean")
    head = Crosshead(offset_m, (area*stiffness).tolist(), support_N_m, torsion_Nm_rad)
    dx = length_m/cells
    conduct = conductivity_W_mK/dx
    gamma = alpha_per_K/capacity_J_m3K
    stretch = length_m*alpha_per_K

    if branch_ceiling_K is not None:
        if not _positive(branch_ceiling_K):
            raise ValueError("positive branch_ceiling_K required")
        enclosure = _capacity(head.k, gap, stretch, gamma/area, initial_K,
                              np.maximum(initial_K, np.max(baths, axis=0)), branch_ceiling_K)

    def recover(y, bath):
        # Cell state U = T exp(-γp) - T0. At fixed U invert the
        # pressure-dependent free overlap by repeated static balances.
        u = y[:n*cells].reshape(n, cells)
        mean = u.mean(axis=1)
        force = np.zeros(n)
        for _ in range(40):
            exponent = gamma*force/area
            rise = mean+(initial_K+mean)*np.expm1(exponent)
            if np.any((initial_K+rise)*stretch*gamma*stiffness >= 1):
                raise ArithmeticError("loss of positive local capacity")
            free = stretch*rise-gap
            trial = head.balance(free)
            if np.max(abs(trial-force)/head.k) <= 1e-16:
                force = trial
                break
            force = trial
        else:
            raise ArithmeticError("crosshead temperature and force failed to converge")
        factor = np.exp(gamma*force/area)
        temp = (u+initial_K)*factor[:, None]
        free = stretch*(temp.mean(axis=1)-initial_K)-gap
        h = background_W_m2K+slope_W_m2K_Pa*force/area
        flux = h*(bath-temp[:, -1])/(1+.5*h/conduct)
        return temp, factor, flux, free, force

    y = np.zeros(n*(cells+1))
    if event_resolution_s is not None and not _positive(event_resolution_s):
        raise ValueError("positive event resolution in seconds required")
    traces = [[] for _ in gap]
    history = []
    index = 0
    for start, end, bath in zip(starts, [*starts[1:], times[-1]], baths):
        def rhs(t, y):
            temp, factor, flux, _, _ = recover(y, bath)
            faces = np.column_stack((np.zeros(n), conduct*np.diff(temp, axis=1), flux))
            rates = np.diff(faces, axis=1)/(dx*capacity_J_m3K*factor[:, None])
            return np.r_[rates.ravel(), flux*area]

        result = solve_ivp(rhs, (start, end), y, method="BDF", rtol=rtol, atol=rtol*1e-3,
                           dense_output=True, max_step=max_step_s or np.inf)
        if not result.success:
            raise RuntimeError(result.message)
        if event_resolution_s is not None:
            from ._axial_intervals import classify
            classify(result, lambda state: recover(state, bath)[-1], traces,
                     event_resolution_s, head, gap, initial_K, stretch, gamma/area, cells)
        y = result.y[:, -1]
        while index < len(times) and (times[index] < end or end == times[-1]):
            t = times[index]
            state = result.sol(t)
            temp, _, flux, free, force = recover(state, bath)
            if np.min(temp) <= 0:
                raise ArithmeticError("nonpositive temperature")
            history.append(dict(time_s=t, temperature_K=temp.tolist(), bath_K=bath.tolist(),
                                inward_J=state[-n:].tolist(), inward_W=(area*flux).tolist(),
                                pressure_Pa=(force/area).tolist(), **head.report(free, force)))
            if audit_balance:
                from ._crosshead_exact import audit
                history[-1]["frozen_balance"] = audit(head, history[-1])
            if overlap_modes_m is not None:
                from ._crosshead_margin import margin
                history[-1]["contact_margin"] = margin(head, free, force, overlap_modes_m)
            index += 1
    output = dict(source=source, centres_m=((np.arange(cells)+.5)*dx).tolist(), history=history)
    if event_resolution_s is not None:
        output["contact_intervals"] = traces
    if branch_ceiling_K is not None:
        output["branch_check"] = enclosure
    return output


def _capacity(k, gap, stretch, beta, initial, upper, ceiling):
    """Sufficient invariant-box test for the exact semidiscrete ODE."""
    # H >= diag(1/k). At static balance F.H.F = F.free, F nonnegative.
    # A cap on true cell temperatures thus bounds the next force iterate.
    root = np.sqrt(k)
    drive = np.maximum(stretch*(ceiling-initial)-gap, 0.)
    radius = np.linalg.norm(root*drive)
    force = root*radius
    exponent = beta*force
    slope = np.max(k*stretch*beta*ceiling)
    if not (np.all(np.isfinite(force)) and np.all(np.isfinite(exponent))
            and math.isfinite(slope)):
        raise ArithmeticError("branch check exceeds numerical range")
    # Compare in log space to avoid overflow for unsuccessful proposals.
    fits = bool(np.all(exponent < np.log(ceiling)-np.log(upper)))
    result = dict(ceiling_K=ceiling, transformed_upper_K=upper.tolist(),
                  force_cap_N=force.tolist(), slope_at_ceiling=float(slope),
                  maps_inside=fits, sufficient=bool(fits and slope < 1))
    if fits:
        result["temperature_cap_K"] = np.exp(np.log(upper)+exponent).tolist()
    return result
