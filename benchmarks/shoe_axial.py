"""Full-face axial reference after first touch, with reversible heating."""
import argparse
import json
import math

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from .shoe_free_bath import study as onset


LENGTH = .02
AREA = 1e-4
CAPACITY = 1e6
EXPANSION = 2e-5
SLOPE = LENGTH*EXPANSION/(1/5e12+LENGTH/70e9)


def profile(cells, time, modes):
    """Cell averages of the detached cosine solution at first contact."""
    centre = (np.arange(cells)+.5)/cells
    value = np.full(cells, 20.)
    for i in range(modes):
        a = i*math.pi
        z = brentq(lambda u: (a+u)*math.sin(u)-8*math.cos(u), 0., math.pi/2)
        mu = a+z
        weight = 2*math.sin(mu)/(mu+math.sin(mu)*math.cos(mu))
        value -= (20*weight*math.exp(-1e-5*time*(mu/LENGTH)**2)
                  *np.cos(mu*centre)*np.sinc(mu/(2*math.pi*cells)))
    return value


def integrate(cells=64, times=(4., 5., 6.), rtol=1e-8, method="BDF",
              reversible=True, pressure_heat=True):
    start = onset(12)["onset_s"][0]
    if (type(cells) is not int or cells < 2 or not 1e-12 <= rtol <= .01
            or not len(times) or not all(start < t < math.inf for t in times)
            or not np.all(np.diff(times) > 0)):
        raise ValueError("check grid, tolerance and increasing times after first contact")
    initial = profile(cells, start, 12)
    dx = LENGTH/cells
    alpha = EXPANSION if reversible else 0.

    def boundary(rise):
        pressure = SLOPE*max(0., float(rise.mean())-5)
        conductance = 4000.+(.01*pressure if pressure_heat else 0.)
        flux = (20-rise[-1])/(1/conductance+dx/20)
        return pressure, flux, rise[-1]+flux*dx/20

    def rhs(t, state):
        rise = state[:-2]
        _, q, _ = boundary(rise)
        effective = CAPACITY-alpha*SLOPE*(300+rise.mean())
        if effective <= 0:
            raise ArithmeticError("nonpositive effective capacity")
        dp = SLOPE*q/(LENGTH*effective)
        power = alpha*(300+rise)*dp
        fluxes = np.r_[0., 10*np.diff(rise)/dx, q]
        rates = (np.diff(fluxes)/dx+power)/CAPACITY
        return np.r_[rates, q*AREA, power.mean()*AREA*LENGTH]

    # Continue the compressive branch only while heating. No unloading model.
    def reversal(t, state):
        return 20-state[-3]

    reversal.terminal = True
    result = solve_ivp(rhs, (start, times[-1]), np.r_[initial, 0., 0.], t_eval=times,
                       method=method, rtol=rtol, atol=rtol*1e-3, events=reversal)
    if not result.success or result.status != 0:
        raise RuntimeError("contact heating interrupted: "+result.message)
    rows = []
    for time, state in zip(times, result.y.T, strict=True):
        rise, heat, work = state[:-2], state[-2], state[-1]
        pressure, q, face = boundary(rise)
        delta = (rise.mean()-initial.mean())*CAPACITY*LENGTH*AREA
        check = alpha*AREA*LENGTH*pressure*(305+pressure/(2*SLOPE))
        rows.append(dict(time_s=time, force_N=pressure*AREA, flux_W_m2=q,
                         face_K=300+face, mean_K=300+rise.mean(), inward_J=heat,
                         reversible_inward_J=work, work_error_J=work-check, residual_J=delta-heat-work))
    return dict(cells=cells, start_s=start, evaluations=result.nfev, method=method,
                rtol=rtol, reversible=reversible, pressure_heat=pressure_heat, rows=rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cells", type=int, default=64)
    p.add_argument("--times", type=float, nargs="+", default=[4., 5., 6.])
    p.add_argument("--rtol", type=float, default=1e-8)
    p.add_argument("--method", choices=("BDF", "Radau"), default="BDF")
    p.add_argument("--no-work", action="store_false", dest="reversible")
    p.add_argument("--no-feedback", action="store_false", dest="pressure_heat")
    print(json.dumps(integrate(**vars(p.parse_args())), allow_nan=False))
