"""Tomanek & Stutts v1 50ss1.csv. Fit TC1–3 only, score TC4–6 after prediction."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from os_physics.thermal import solve

SHA256 = "79a4ddaf74759d82b4e3d6d133e1c9bf8e050a5aeee91a526005a1ce705d8afa"
L, D, RHO, C = .150, .003175, 8030., 502.
AREA, PERIMETER = np.pi*D**2/4, np.pi*D
X = np.arange(6)*.007
BATH = 300.  # arbitrary common Kelvin reference for the excess-temperature network


def training(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != SHA256:
        raise ValueError("expected unmodified v1 Raw_Data/50ss1.csv")
    a = np.loadtxt(path, delimiter=",", skiprows=1, usecols=(0, 1, 2, 3, 7))
    if a.shape != (4009, 5) or not np.all(a[:, 4] == 40):
        raise ValueError("unexpected clock or PWM")
    return a[:, 0], a[:, 1:4]


def modes(times, params, n=150):
    """Exact time solution on the same half-end-volume network for fitting."""
    p, h, k = params
    j = np.arange(n+1)
    rates = (4*k*(np.sin(j*np.pi/(2*n))*n/L)**2+h*PERIMETER/AREA)/(RHO*C)
    coeff = np.full(n+1, 2.)
    coeff[[0, -1]] = 1.
    shape = np.cos(np.outer(j*np.pi/L, X[:3]))
    return -np.expm1(-np.outer(times, rates)) @ ((p*coeff/(RHO*C*AREA*L*rates))[:, None]*shape)


def fit(times, measured):
    if measured.shape != (len(times), 3):
        raise ValueError("use TC1 to TC3 only")
    def residual(z):
        return (modes(times, np.exp(z))-measured).ravel()

    solution = least_squares(residual, np.log([1., 100., 15.]), ftol=1.e-11, xtol=1.e-11)
    if not solution.success:
        raise RuntimeError(solution.message)
    return np.exp(solution.x), np.linalg.svd(solution.jac, compute_uv=False)


def network(times, params, n=150, steps=0):
    p, h, k = params
    dx = L/n
    lengths = np.full(n+1, dx)
    lengths[[0, -1]] *= .5
    data = dict(power_W=[p]+[0.]*n, links=[[i, i+1, k*AREA/dx] for i in range(n)],
                convection=[[i, h*PERIMETER*d, BATH] for i, d in enumerate(lengths)])
    if times is None:
        history = np.asarray(solve(**data)["temperature_K"])[None, :]
    else:
        count = steps or 1
        clock = np.interp(np.arange((len(times)-1)*count+1)/count, np.arange(len(times)), times)
        data.update(times_s=clock.tolist(), initial_K=[BATH]*(n+1),
                    capacity_J_K=(RHO*C*AREA*lengths).tolist(),
                    integrator="backward_euler" if steps else "exponential")
        history = np.asarray(solve(**data)["history_K"])[::count]
    if n % 150:
        raise ValueError("require sensor-aligned grid")
    return history[:, np.arange(6)*7*(n//150)]-BATH


def steady(params):
    p, h, k = params
    m = np.sqrt(h*PERIMETER/(k*AREA))
    return p*np.cosh(m*(L-X))/(k*AREA*m*np.sinh(m*L))


def predict(times, train):
    params, singular = fit(times, train)
    primary = network(times, params)
    out = dict(power_W=params[0], h_W_m2K=params[1], k_W_mK=params[2],
               log_parameter_singular_values_K=singular.tolist(),
               max_training_solver_difference_K=float(abs(primary[:, :3]-modes(times, params)).max()),
               training_rmse_K=np.sqrt(np.mean((primary[:, :3]-train)**2, axis=0)).tolist())
    return primary, params, out


def study(path, score=False, save=None):
    times, train = training(path)
    primary, params, out = predict(times, train)
    out["steady_exact_K"] = steady(params).tolist()
    out["steady_difference_K"] = {n: (network(None, params, n)[0]-steady(params)).tolist()
                                  for n in (150, 300, 600)}
    out["max_change_K"] = {}
    for name, n, steps in (("half_mm", 300, 0), ("euler", 150, 1), ("half_step", 150, 2)):
        change = network(times, params, n, steps)-primary
        out["max_change_K"][name] = np.max(abs(change), axis=0).tolist()
    if score:
        observed = np.loadtxt(path, delimiter=",", skiprows=1, usecols=(4, 5, 6))
        diff = primary[:, 3:]-observed
        out.update(mean_signed_K=diff.mean(axis=0).tolist(),
                   rmse_K=np.sqrt((diff**2).mean(axis=0)).tolist(),
                   last_difference_K=diff[-1].tolist())
        if save:
            with save.open("x") as stream:
                np.savetxt(stream, np.column_stack((times, primary[:, 3:], diff)),
                           header="time_s,p21_K,p28_K,p35_K,error21_K,error28_K,error35_K",
                           comments="", delimiter=",")
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("file", type=Path)
    p.add_argument("--score", action="store_true")
    p.add_argument("--save", type=Path)
    args = p.parse_args()
    if args.save and not args.score:
        p.error("--save requires --score")
    print(json.dumps(study(args.file, args.score, args.save), allow_nan=False))
