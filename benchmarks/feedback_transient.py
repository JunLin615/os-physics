"""Perturb each thermal branch with constant incident power and instantaneous optics."""
import argparse
import json

import numpy as np
from scipy.integrate import solve_ivp

from .feedback_pair import absorbed, candidates, growth


def path(pair, share, perturbation_K, duration_s, method, max_step_s=.001):
    """Apply the same initial increment to all three free temperatures."""
    initial = np.array([pair[0], pair[1], pair[0]])+perturbation_K
    if not np.isfinite(initial).all() or not 0 < duration_s < np.inf or not 0 < share < 1:
        raise ValueError("check initial temperatures, power split and duration")

    def rate(t, state):
        u, x, y = state[:3]
        if not np.all((state[:3] >= 300) & (state[:3] <= 360)):
            raise ValueError("thermal stage outside modeled range")
        a, b = absorbed(u, 1-share), absorbed(x, share)
        flux = np.array([a+(300+x+y-3*u)/60, b+(u-x)/60, (u-y)/60])
        # Invert C_ff = (I + 11ᵀ)/120000 J/K. The thermostat reaction
        # includes the fixed row of the consistent capacity matrix.
        speed = 120000*(flux-flux.sum()/4)
        bath = (u-300)/60-speed.sum()/120000
        return np.r_[speed, a+b, bath]

    result = solve_ivp(rate, (0., duration_s), np.r_[initial, 0., 0.], method=method,
                       max_step=max_step_s, rtol=1e-11, atol=1e-13, dense_output=True)
    if not result.success:
        raise RuntimeError(result.message)
    final = result.y[:3, -1]
    energy, loss = result.y[3:, -1]
    stored = (final-initial).sum()/24000
    samples = duration_s*np.array([0., .01, .1, .5, 1.])
    return dict(method=method, initial_K=initial.tolist(), final_K=final.tolist(),
                samples_s=samples.tolist(), temperatures_K=result.sol(samples)[:3].T.tolist(),
                absorbed_J=float(energy), bath_J=float(loss), stored_J=float(stored),
                imbalance_J=float(energy-loss-stored),
                final_rate_K_s=rate(duration_s, final)[:3].tolist())


def study(share=.25, increment_K=.001, duration_s=.25, max_step_s=.001):
    if not 0 < increment_K < np.inf or not 0 < max_step_s < np.inf:
        raise ValueError("use a positive perturbation and time step")
    roots, excluded = candidates(share, 600)
    rows = []
    for pair in roots:
        for sign in (-1, 1):
            row = dict(pair_K=pair, perturbation_K=sign*increment_K)
            rows.append(row)
            try:
                row["growth_per_s"] = growth(pair, share, .0001)
                for method in ("Radau", "DOP853"):
                    row[method] = path(pair, share, sign*increment_K, duration_s, method, max_step_s)
                delta = np.subtract(row["Radau"]["temperatures_K"], row["DOP853"]["temperatures_K"])
                row["max_sample_difference_K"] = float(abs(delta).max())
            except (ValueError, RuntimeError) as exc:
                row["unresolved"] = str(exc)
    return dict(x_share=share, max_step_s=max_step_s, excluded_grid_points=excluded, rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--share", type=float, default=.25)
    parser.add_argument("--increment-K", type=float, default=.001)
    parser.add_argument("--duration-s", type=float, default=.25)
    parser.add_argument("--max-step-s", type=float, default=.001)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
