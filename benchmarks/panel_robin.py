"""Compare a convecting pulse and lagged strip on three independent spaces."""
import argparse
import json

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq
from scipy.special import exprel

from os_physics._panel_history import _enclose
from os_physics.project import run
from .panel_alarm import case
from .panel_strip import thermometer
from .panel_tensor import axis

STRIP = (.55, .95)


def spectrum(n, h, tau):
    """Steady amplitudes, rates, instantaneous tail and filtered step error."""
    # X=sin(u*x/L), u*cos(u)+Bi*sin(u)=0. Solve in the local half-period.
    bi = h/1000
    roots = []
    for a in np.pi*(np.arange(n)+.5):
        roots.append(a+brentq(lambda d: (a+d)*np.sin(d)-bi*np.cos(d), 0, np.pi/2))
    x = np.array(roots)
    residues = np.sin(x)**2/(.5-np.sin(2*x)/(4*x))
    y = np.pi*np.arange(1, n+1, 2)
    lo, hi = STRIP
    q = -8.e4*(np.sin(y*hi)-np.sin(y*lo))/((hi-lo)*y**3)
    square = x[:, None]**2+y**2
    impedance = .001*residues[:, None]/square
    steady = .001/(bi+y/np.tanh(y))
    missing = steady-impedance.sum(axis=0)
    # Each missing axial term has positive impedance. Replacing its step
    # by its steady value incurs at most b*integral(exp(-r*t)) = b/r.
    min_rate = .1*np.pi**2*(n+.5)**2
    axial = abs(q) @ abs(missing)*min(1., 1/(tau*min_rate))
    transverse = 8*2e6*.01**2/(30*np.pi**4*(hi-lo)*n**3)
    return (impedance*q).ravel(), .1*square.ravel(), float(missing @ q), float(axial+transverse)


def quadratic(n, h):
    grid = np.linspace(0., 1., n+1)
    _, mx, kx, _ = axis(1-(1-grid)**2, 2)
    kx[-1, -1] += h/1000
    y, my, ky, w = axis(grid, 2, STRIP)
    rx, vx = eigh(kx[1:, 1:], mx[1:, 1:])
    ry, vy = eigh(ky, my)
    rates = .1*(rx[:, None]+ry)
    flux = (2e4*(y-.5) @ my @ vy)*(w @ vy)
    return (np.outer(vx[-1]**2, flux)/1e4/rates).ravel(), rates.ravel(), 0., 0.


def filtered(coeff, rate, tail, error, tau, threshold):
    b = 1/tau
    def step(t):
        decay = np.exp(-np.minimum(rate, b)*t)*exprel(-abs(rate-b)*t)
        instant = -np.expm1(-b*t)
        return np.r_[coeff*(instant-b*t*decay), tail*instant]

    rows = []
    for start in (0., .1):
        def terms(t):
            return step(t) if not start else np.r_[step(t+start), -step(t)]
        bound = error*(2 if start else 1)
        alarm = _enclose(terms, 0., .1, threshold, 5e-6 if bound else 1e-7, bound+1e-10, max_panels=512)
        rows.append(dict(end_rise_K=float(terms(.1).sum()), tail_K=bound, alarm=alarm))
    return summary(rows)


def summary(rows):
    return dict(intervals=rows, hot_s=np.sum([r["alarm"]["duration_s"] for r in rows], axis=0).tolist())


def registered(n, h, tau, threshold):
    knots = 1-np.linspace(1., 0., n+1)**2
    data = case(n, True, shape=[n, 1, n], axis_fractions=dict(x=knots.tolist()))
    data["pulse"].update(sensor=thermometer(STRIP), probe_tau_s=tau, surface_h_W_m2K=h or None)
    data["pulse"]["alarm"]["threshold_K"] = 300+threshold
    return data


def compare(n, h=1000., tau=.005, threshold=.45, method="spectrum"):
    if (type(n) is not int or n < 1 or not 0 <= h < np.inf or not 0 < tau < np.inf
            or not 0 < threshold < np.inf):
        raise ValueError("check divisions, convection, time constant and positive rise")
    result = dict(n=n, h_W_m2K=h, tau_s=tau, threshold_K=threshold, method=method)
    if method == "registered":
        out = run(registered(n, h, tau, threshold), "import_loads")
        for name, series in out["continuous"].items():
            result[name] = summary([dict(end_rise_K=r["probe"]["end_K"]-300,
                                         alarm=r["probe"]["alarm"]) for r in series["observation"]])
    else:
        if method not in ("spectrum", "quadratic"):
            raise ValueError("unknown method")
        params = spectrum(n, h, tau) if method == "spectrum" else quadratic(n, h)
        result.update(filtered(*params, tau, threshold))
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--h", type=float, default=1000.)
    p.add_argument("--tau", type=float, default=.005)
    p.add_argument("--threshold", type=float, default=.45)
    p.add_argument("--spectrum", type=int, nargs="*", default=[128])
    p.add_argument("--quadratic", type=int, nargs="*", default=[8, 16, 32])
    p.add_argument("--registered", type=int, nargs="*", default=[4, 8])
    args = p.parse_args()
    for method in ("spectrum", "quadratic", "registered"):
        for n in getattr(args, method):
            print(json.dumps(compare(n, args.h, args.tau, args.threshold, method),
                             allow_nan=False), flush=True)
