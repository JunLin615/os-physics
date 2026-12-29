"""Free equibiaxial laminate, small strain and uniform curvature."""

import numpy as np


def solve(layers, radius_m):
    """Integrate force and moment about the stiffness centroid, bottom layer first."""
    if radius_m <= 0 or not layers:
        raise ValueError("need positive radius_m and at least one layer")
    t = np.array([a["thickness_m"] for a in layers], float)
    E = np.array([a["E_Pa"] for a in layers], float)
    nu = np.array([a["nu"] for a in layers], float)
    if np.any((t <= 0) | (E <= 0) | (nu <= -1) | (nu >= .5)):
        raise ValueError("need positive thickness and modulus, -1 < nu < 0.5")
    B = E / (1 - nu)
    free = np.array([a.get("alpha_per_K", 0) * a.get("delta_K", 0)
                     - a.get("intrinsic_Pa", 0) / b for a, b in zip(layers, B)])
    z = np.cumsum(t) - t / 2
    w = B * t
    centroid = np.average(z, weights=w)
    d = z - centroid
    strain = np.average(free, weights=w)
    slope = (w * d) @ free / (w @ (d**2 + t**2 / 12))
    mean = B * (strain + slope * d - free)
    edge = mean[:, None] + (B * slope * t / 2)[:, None] * [-1, 1]
    return dict(curvature_per_m=-slope, sag_m=-slope * radius_m**2 / 2,
                centroid_m=centroid, centroid_strain=strain, stress_bottom_top_Pa=edge.tolist(),
                force_N_per_m=mean @ t, moment_N=(mean * t) @ d + slope * (B @ t**3) / 12)
