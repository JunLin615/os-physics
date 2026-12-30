"""Two optical temperatures, a scalar elimination and a thermal stability check."""
import argparse
import json

import numpy as np
from scipy.linalg import eigvalsh
from scipy.optimize import brentq

from .feedback_roots import problem
from .feedback_stack import power
from os_physics.feedback import iterate


def absorbed(t, watts):
    """Normal-incidence multiple reflections for the synthetic heater."""
    n = 3.5+.005*(t-300)+.002j
    a, b = (1-n)/(1+n), (n-1.5)/(n+1.5)
    z = np.exp(2j*np.pi*n*5000/532)
    den = 1+a*b*z*z
    return watts*(1-abs((a+b*z*z)/den)**2-1.5*abs((1+a)*(1+b)*z/den)**2)


def candidates(share, intervals):
    if not 0 < share < 1 or type(intervals) is not int or intervals < 1:
        raise ValueError("use an interior power split and positive interval count")

    def origin(t):
        return t-60*absorbed(t, share)

    def residual(t):
        u = origin(t)
        if not 300 <= u <= 360:
            return np.nan
        return u-300-60*(absorbed(u, 1-share)+absorbed(t, share))

    grid = np.linspace(300., 360., intervals+1)
    values = np.array([residual(t) for t in grid])
    roots = []
    for i, v in enumerate(values):
        if v == 0.:
            t = grid[i]
        elif i and values[i-1]*v < 0:
            t = brentq(residual, grid[i-1], grid[i], xtol=1e-12)
        else:
            continue
        roots.append([float(origin(t)), float(t)])
    return roots, int(np.isnan(values).sum())


def growth(pair, share, h):
    """Consistent heat capacity for 1 MJ/(m³ K), instantaneous optical law."""
    t = np.array(pair)
    if min(t)-h < 300 or max(t)+h > 360 or h <= 0:
        raise ValueError("temperature derivative outside law")
    w = np.array([1-share, share])
    slope = (absorbed(t+h, w)-absorbed(t-h, w))/(2*h)
    k = np.array([[3., -1., -1.], [-1., 1., 0.], [-1., 0., 1.]])/60
    c = (np.ones((3, 3))+np.eye(3))*1.e-3/120
    jac = np.diag([*slope, 0.])-k
    return float(eigvalsh(jac, c)[-1])


def study(share, intervals, optical):
    case, beam, law = problem()
    ray, = beam["rays"]
    beam["rays"] = [dict(ray, power_W=1-share), dict(ray, point_m=[.001, 0., 0.], power_W=share)]
    pairs, invalid = candidates(share, intervals)
    rows = []
    for pair in pairs:
        row = dict(pair_K=pair)
        rows.append(row)
        q = np.array([power(r, beam["stack"], t-300., law["dn_per_K"], law["dk_per_K"])[2]
                      for r, t in zip(beam["rays"], pair)])
        row["matrix_residual_K"] = (np.array(pair)-300-60*np.array([[1, 1], [1, 2]]) @ q).tolist()
        try:
            row["growth_per_s"] = [growth(pair, share, h) for h in (.001, .0001)]
            live = iterate(case, beam, optical, initial_temperature_K=pair, max_iterations=1,
                           tolerance_K=1e-8, **law)
            row["live"] = live["trace"][0]
        except (ValueError, RuntimeError) as exc:
            row["unresolved"] = str(exc)
    return dict(x_share=share, intervals=intervals, excluded_grid_points=invalid, roots=rows)


if __name__ == "__main__":
    from os_photonics import session
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shares", nargs="+", type=float, default=[.25, .5, .75])
    parser.add_argument("--intervals", type=int, default=600)
    args = parser.parse_args()
    with session() as optical:
        for f in args.shares:
            print(json.dumps(study(f, args.intervals, optical), allow_nan=False))
