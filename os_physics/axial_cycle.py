"""Quasistatic rod with a pressure-sensitive stop and a stepped bath."""
import math

import numpy as np
from scipy.integrate import solve_ivp


def _crossings(solution, threshold):
    """All simple roots on the cubic Radau interpolants, including hidden pairs."""
    knots = np.array([0., 1/3, 2/3, 1.])
    times = solution.t[:-1, None]+np.diff(solution.t)[:, None]*knots
    values = solution.sol(times.ravel())[0].reshape(times.shape)-threshold
    coeff = np.linalg.solve(np.vander(knots, 4), values.T).T
    for a, b, poly in zip(solution.t, solution.t[1:], coeff):
        for root in sorted(x.real for x in np.roots(poly) if x.imag == 0 and 0 < x.real <= 1):
            sign = np.polyval(np.polyder(poly), root)
            if sign:
                yield dict(time_s=float(a+(b-a)*root), event="enter" if sign > 0 else "leave")


def solve(*, source, length_m, area_m2, E_Pa, alpha_per_K, conductivity_W_mK,
          capacity_J_m3K, gap_m, stiffness_N_m3, background_W_m2K, slope_W_m2K_Pa,
          initial_K, bath_steps, times_s, cells, rtol=1e-8, max_step_s=None):
    """Supply [start_s, kelvin] pairs. The bath changes before the flux readout."""
    def valid(x):
        return type(x) in (int, float) and math.isfinite(x)

    positive = (length_m, area_m2, E_Pa, alpha_per_K, conductivity_W_mK,
                capacity_J_m3K, stiffness_N_m3, initial_K, rtol)
    if (not isinstance(source, str) or not source.strip()
            or not all(valid(x) and x > 0 for x in positive)
            or not all(valid(x) and x >= 0 for x in (gap_m, background_W_m2K, slope_W_m2K_Pa))
            or type(cells) is not int or cells < 2 or not 1e-12 <= rtol <= .01
            or max_step_s is not None and not (valid(max_step_s) and max_step_s > 0)):
        raise ValueError("check source, rod, stop, cell count and integration settings")

    def ordered(seq):
        return (isinstance(seq, list) and seq and all(map(valid, seq)) and seq[0] == 0
                and all(a < b for a, b in zip(seq, seq[1:])))

    if not ordered(times_s) or len(times_s) < 2:
        raise ValueError("give increasing output times from zero")
    if (not isinstance(bath_steps, list)
            or not all(isinstance(x, list) and len(x) == 2 and valid(x[1]) and x[1] > 0
                       for x in bath_steps)
            or not ordered([x[0] for x in bath_steps]) or bath_steps[-1][0] >= times_s[-1]):
        raise ValueError("give increasing [start_s, positive K] from zero before the last output")

    dx = length_m/cells
    conduct = conductivity_W_mK/dx
    volume = length_m*area_m2
    threshold = gap_m/(length_m*alpha_per_K)
    slope = length_m*alpha_per_K/(1/stiffness_N_m3+length_m/E_Pa)
    factor = alpha_per_K*slope/capacity_J_m3K
    linear = 1-factor*(initial_K+threshold)

    def recover(y, bath):
        # y[0] is cumulative heat divided by total capacity. Invert the
        # integrated reversible heat on the positive-capacity branch.
        excess = y[0]-threshold
        over = 0.
        if excess > 0:
            disc = linear**2-2*factor*excess
            if linear <= 0 or disc <= 0:
                raise ArithmeticError("nonpositive effective heat capacity")
            over = 2*excess/(linear+math.sqrt(disc))
        p = slope*over
        scale = math.exp(factor*over)
        rise = (y[1:]-y[1:].mean())*scale + (threshold+over if excess > 0 else y[0])
        h = background_W_m2K+slope_W_m2K_Pa*p
        flux = h*(bath-initial_K-rise[-1])/(1+.5*h/conduct)
        return rise, p, flux, scale

    history, crossings = [], []
    state = np.zeros(cells+1)
    evaluations = index = 0
    ends = [x[0] for x in bath_steps[1:]]+[times_s[-1]]
    for (start, bath), end in zip(bath_steps, ends):
        def rhs(t, y):
            rise, _, flux, scale = recover(y, bath)
            faces = np.r_[0., conduct*np.diff(rise), flux]
            rates = np.diff(faces)/(dx*capacity_J_m3K)
            mean = flux/(length_m*capacity_J_m3K)
            return np.r_[mean, (rates-mean)/scale]

        result = solve_ivp(rhs, (start, end), state, method="Radau", dense_output=True,
                           max_step=max_step_s or np.inf, rtol=rtol, atol=rtol*1e-3)
        if not result.success:
            raise RuntimeError(result.message)
        state = result.y[:, -1]
        evaluations += result.nfev
        crossings.extend(_crossings(result, threshold))
        while index < len(times_s) and (times_s[index] < end or end == times_s[-1]):
            t = times_s[index]
            y = result.sol(t)
            rise, p, flux, _ = recover(y, bath)
            if initial_K+min(rise) <= 0:
                raise ArithmeticError("nonpositive temperature")
            travel = dx*np.cumsum(alpha_per_K*rise-p/E_Pa)
            work = alpha_per_K*volume*p*(initial_K+threshold+p/(2*slope))
            history.append(dict(time_s=t, bath_K=bath, mean_K=initial_K+rise.mean(),
                                temperature_K=(initial_K+rise).tolist(),
                                face_K=initial_K+rise[-1]+.5*flux/conduct,
                                pressure_Pa=p, compression_N=p*area_m2,
                                gap_m=max(0., gap_m-travel[-1]), displacement_m=[0., *travel.tolist()],
                                inward_W=flux*area_m2, inward_J=y[0]*capacity_J_m3K*volume,
                                reversible_inward_J=work, sensible_J=rise.mean()*capacity_J_m3K*volume))
            index += 1
    return dict(source=source, history=history, crossings=crossings, evaluations=evaluations,
                centres_m=((np.arange(cells)+.5)*dx).tolist(), edges_m=np.linspace(0., length_m, cells+1).tolist())
