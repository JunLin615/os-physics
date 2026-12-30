"""Exact thermal response to piecewise linear friction power in a lumped sensor."""
import json

import numpy as np
from scipy.special import hyp1f1

from .shoe_drive_rates import segment


def sensor(edges_s, power_W, capacity_J_K, conductance_W_K):
    """Zero initial rise, constant bath. Each interval has distinct endpoint powers."""
    edges = np.asarray(edges_s, float)
    power = np.asarray(power_W, float)
    c, g = capacity_J_K, conductance_W_K
    if (edges.ndim != 1 or len(edges) < 2 or power.shape != (len(edges)-1, 2)
            or not np.isfinite(edges).all() or not np.isfinite(power).all()
            or np.any(power < 0) or min(np.diff(edges)) <= 0
            or not 0 < c < np.inf or not 0 <= g < np.inf):
        raise ValueError("ordered times, nonnegative power pairs and valid sensor required")
    y = peak = 0.
    when = edges[0]
    rises = []
    for a, dt, (left, right) in zip(edges, np.diff(edges), power):
        def value(t):
            # Exponential convolution against each linear endpoint shape.
            z = -g*t/c
            p = left+(right-left)*(t/dt)
            return y*np.exp(z)+.5*t/c*(left*hyp1f1(2, 3, z)+p*hyp1f1(1, 3, z))

        if g > 0 and left > right and left > g*y:
            # Differentiate the thermal equation once. A falling ramp
            # can turn an initially positive heating rate through zero.
            t = c/g*np.log1p(g*dt/c*(left-g*y)/(left-right))
            if 0 < t < dt and value(t) > peak:
                peak, when = value(t), a+t
        y = value(dt)
        rises.append(float(y))
        if y > peak:
            peak, when = y, a+dt
    return dict(rise_K=rises, peak_K=float(peak), peak_s=float(when),
                input_J=float(np.diff(edges)@power.mean(axis=1)))


def compare():
    row = segment([[5e6, 1e6], [-5e6, 2e6]], [5e-5]*2, 0., .001, 1e8,
                  initial_Pa=[5e5, 2e5])
    if "unresolved" in row:
        return row
    edges = [0.]+[r["end_s"] for r in row["intervals"]]
    power = [[sum(r["start_W"]), sum(r["end_W"])] for r in row["intervals"]]
    mean = row["dissipated_J"]/edges[-1]
    return dict(mechanics=row, event=sensor(edges, power, .001, 10.),
                averaged=sensor([0., edges[-1]], [[mean, mean]], .001, 10.))


if __name__ == "__main__":
    print(json.dumps(compare(), allow_nan=False))
