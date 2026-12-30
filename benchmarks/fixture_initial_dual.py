"""Transpose the linearized exposure to the initial displacement."""
import numpy as np
from scipy.sparse.linalg import splu


def pulls(mass, stiffness, damping, probe, dt, steps, gate, *, endpoints=None, load_weights=None):
    """Two gradient vectors, with independent or equilibrium initial acceleration."""
    left, right = gate
    if (type(steps) is not int or steps < 1 or not 0 < dt < np.inf
            or not 0 <= left < right <= dt*steps):
        raise ValueError("check step count and exposure")
    b, c = dt/2, (dt/2)**2
    if endpoints is not None and len(endpoints) != steps:
        raise ValueError("one tangent and damping pair per right endpoint required")
    solve = None
    u, v, a = np.zeros((3, len(probe)))
    for i in reversed(range(steps)):
        lo, hi = max(left-i*dt, 0.), min(right-i*dt, dt)
        z = y = x = 0.
        if lo < hi:
            # Exposed displacement = u0 + t*v0 + t^2*(v1-v0)/(2*dt).
            z = (hi-lo)/(right-left)
            x = z*(hi**2+hi*lo+lo**2)/(6*dt)
            y = z*(hi+lo)/2-x
        v = v+x*probe
        # Back through corrected states and endpoint equilibrium.
        k, d = (stiffness, damping) if endpoints is None else endpoints[i]
        if solve is None or endpoints is not None:
            solve = splu((mass+b*d+c*k).tocsc()).solve
        dual = solve(a+c*u+b*v, trans="T")
        if load_weights is not None:
            load_weights[i+1] = dual
        trial = u-k.T @ dual
        speed = v-d.T @ dual
        u, v, a = trial+z*probe, dt*trial+speed+y*probe, c*trial+b*speed
    return dict(zero=u, consistent=u-stiffness.T @ splu(mass.tocsc()).solve(a, trans="T"))


def tail(mass, vectors, change, gradients):
    """Dual norm on the omitted subspace with the actual omitted mass norm."""
    solve = splu(mass.tocsc()).solve

    def omit(vector):
        return vector-vectors @ (vectors.T @ (mass @ vector))

    high = omit(change)
    result = {}
    for name, grad in gradients.items():
        dual = omit(solve(grad))
        radius = np.sqrt((dual @ (mass @ dual))*(high @ (mass @ high)))
        result[name] = dict(total_nrad=float(grad @ change), omitted_nrad=float(grad @ high),
                            radius_nrad=float(radius))
    return result
