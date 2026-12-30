"""Axial free expansion into a uniform elastic stop under a constant warm bath."""
import math

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def _detached_check(biot, time_scale, fraction, modes, onset):
    """Bracket the first crossing using the positive detached mean deficit."""
    if type(modes) is not int or modes < 1:
        raise ValueError("reference_modes must be a positive integer")
    result = dict(modes=modes, biot=biot)
    if fraction == 0:
        return dict(result, status="initial_touch", interval_s=[0., 0.])
    if biot == 0 or fraction >= 1:
        return dict(result, status="no_finite_touch")
    terms = []
    for n in range(modes):
        a = n*math.pi
        z = brentq(lambda u: u-math.atan2(biot, a+u), 0., math.pi/2,
                   xtol=1e-100, maxiter=500)
        mu = a+z
        weight = 2*(math.sin(z)/mu)**2/(1+math.sin(z)*math.cos(z)/mu)
        terms.append((weight, mu**2))
    missing = max(0., 1-math.fsum(w for w, _ in terms))
    next_rate = (modes*math.pi)**2
    # Solve in units of the slowest time constant. The entire deficit
    # decays at least as fast as that mode.
    first = terms[0][1]
    stop = -math.log1p(-fraction)
    if not first or not math.isfinite(time_scale/first):
        raise ArithmeticError("detached time scale outside numerical range")

    def crossing(early):
        def residual(u):
            age = u/first
            rise = math.fsum(-w*math.expm1(-rate*age) for w, rate in terms)
            tail = missing if early else -missing*math.expm1(-next_rate*age)
            return rise+tail-fraction
        if residual(0.) >= 0:
            return 0.
        if residual(stop) <= 0:
            return stop*time_scale/first
        return brentq(residual, 0., stop, xtol=1e-100, maxiter=500)*time_scale/first

    lo, hi = sorted([crossing(True), crossing(False)])
    # The maximum inward flux is the initial bath flux.
    lo = max(lo, min(hi, fraction*time_scale/biot))
    result.update(status="finite_touch", interval_s=[lo, hi], omitted_weight=missing)
    if onset is not None:
        result["computed_minus_reference_s"] = [onset-hi, onset-lo]
    return result


def solve(*, source, length_m, area_m2, E_Pa, alpha_per_K, conductivity_W_mK,
          capacity_J_m3K, gap_m, stiffness_N_m3, background_W_m2K, slope_W_m2K_Pa,
          initial_K, bath_K, times_s, cells, rtol=1e-8, method="BDF", reference_modes=None):
    """Insulated sides and base, free lateral motion, compression positive."""
    if not isinstance(source, str) or not source.strip():
        raise ValueError("describe the material and contact law source")

    def number(x):
        return type(x) in (int, float) and math.isfinite(x)

    positive = (length_m, area_m2, E_Pa, alpha_per_K, conductivity_W_mK,
                capacity_J_m3K, stiffness_N_m3, initial_K, bath_K, rtol)
    if (not all(number(x) and x > 0 for x in positive)
            or not all(number(x) and x >= 0 for x in (gap_m, background_W_m2K, slope_W_m2K_Pa))
            or bath_K <= initial_K):
        raise ValueError("check positive material and geometry, nonnegative gap and conductance, warmer bath")
    if (not isinstance(times_s, list) or len(times_s) < 2 or not all(map(number, times_s))
            or times_s[0] != 0 or not all(a < b for a, b in zip(times_s, times_s[1:]))):
        raise ValueError("give increasing times in seconds from zero")
    if (type(cells) is not int or cells < 2 or not 1e-12 <= rtol <= .01
            or method not in ("BDF", "Radau")):
        raise ValueError("use at least two cells, rtol in [1e-12,.01] and BDF or Radau")

    dx = length_m/cells
    conduct = conductivity_W_mK/dx
    volume = length_m*area_m2
    threshold = gap_m/(length_m*alpha_per_K)
    slope = length_m*alpha_per_K/(1/stiffness_N_m3+length_m/E_Pa)
    delta = bath_K-initial_K

    def boundary(rise):
        pressure = slope*max(0., float(rise.mean())-threshold)
        h = background_W_m2K+slope_W_m2K_Pa*pressure
        flux = h*(delta-rise[-1])/(1+.5*h/conduct)
        return pressure, flux

    def touch(t, y):
        return y[:-1].mean()-threshold

    def reversal(t, y):
        return delta-y[-2]

    touch.terminal = reversal.terminal = True
    touch.direction = 1
    reversal.direction = -1

    def advance(start, state, engaged):
        def rhs(t, y):
            rise = y[:-1]
            if engaged:
                _, flux = boundary(rise)
                effective = capacity_J_m3K-alpha_per_K*slope*(initial_K+rise.mean())
                if effective <= 0 and flux != 0:
                    raise ArithmeticError("nonpositive effective heat capacity")
                dp = slope*flux/(length_m*effective) if flux else 0.
            else:
                # Do not activate pressure feedback in a trial step past touch.
                flux = background_W_m2K*(delta-rise[-1])/(1+.5*background_W_m2K/conduct)
                dp = 0.
            faces = np.r_[0., conduct*np.diff(rise), flux]
            power = np.diff(faces)/dx+alpha_per_K*(initial_K+rise)*dp
            return np.r_[power/capacity_J_m3K, flux*area_m2]

        result = solve_ivp(rhs, (start, times_s[-1]), state, method=method, dense_output=True,
                           events=reversal if engaged else touch, rtol=rtol, atol=rtol*1e-3)
        if not result.success:
            raise RuntimeError(result.message)
        if engaged and result.status == 1:
            raise RuntimeError("heat reversal reached, unloading is unsupported")
        return result

    state = np.zeros(cells+1)
    onset = 0. if not gap_m else None
    free = contact = None
    if onset is None:
        free = advance(0., state, False)
        if free.status == 1:
            onset = float(free.t_events[0][0])
            state = free.y_events[0][0]
    if onset is not None and onset < times_s[-1]:
        contact = advance(onset, state, True)
    rows = []
    for t in times_s:
        branch = contact if contact is not None and t >= onset else free
        y = branch.sol(t)
        rise = y[:-1]
        p, flux = boundary(rise)
        strain = alpha_per_K*rise-p/E_Pa
        travel = dx*np.cumsum(strain)
        work = alpha_per_K*volume*p*(initial_K+threshold+p/(2*slope))
        stored = volume*capacity_J_m3K*rise.mean()
        rows.append(dict(time_s=t, mean_K=initial_K+rise.mean(),
                         face_K=initial_K+rise[-1]+.5*flux/conduct,
                         temperature_K=(initial_K+rise).tolist(),
                         displacement_m=[0., *travel.tolist()], pressure_Pa=p,
                         compression_N=p*area_m2, gap_m=max(0., gap_m-travel[-1]),
                         inward_W=flux*area_m2, inward_J=y[-1], sensible_J=stored,
                         reversible_inward_J=work, residual_J=stored-y[-1]-work))
    result = dict(source=source, method=method, rtol=rtol, touch_s=onset, history=rows,
                centres_m=((np.arange(cells)+.5)*dx).tolist(),
                edges_m=np.linspace(0., length_m, cells+1).tolist(),
                evaluations=sum(r.nfev for r in (free, contact) if r is not None))
    if reference_modes is not None:
        result["detached"] = _detached_check(
            background_W_m2K*length_m/conductivity_W_mK,
            length_m**2*capacity_J_m3K/conductivity_W_mK, threshold/delta, reference_modes, onset)
    return result
