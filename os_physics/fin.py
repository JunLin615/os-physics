"""Causal temperature transfer down a uniform fin with an insulated tip."""
import math

import numpy as np
from scipy.special import erfc, erfcx


def _moments(t, d, alpha, decay):
    """Cumulative mass and first moment of one Dirichlet boundary image."""
    m, p = np.zeros_like(t), np.zeros_like(t)
    active = t > 0
    age = t[active]
    x = d/(2*np.sqrt(alpha*age))
    y = np.sqrt(decay*age)
    base = np.exp(-x*x-y*y)
    early = .5*np.exp(-2*x*y)*erfc(x-y)
    late = .5*base*erfcx(x+y)
    m[active] = early+late
    # Avoid subtracting nearly equal transforms for very small loss.
    small = y < .01
    moment = np.empty_like(age)
    if np.any(~small):
        moment[~small] = (early[~small]-late[~small])*d/(2*math.sqrt(alpha*decay))
    z = x[small]
    term = z*np.exp(-z*z)/math.sqrt(math.pi)
    integral = erfc(z)
    series = np.zeros_like(z)
    for n in range(1, 5):
        integral = (term-z*z*integral)/(n-.5)
        series += integral*(-y[small]**2)**(n-1)/math.factorial(n-1)
    moment[small] = age[small]*series
    p[active] = moment
    return m, p


def solve(times_s, boundary_K, length_m, position_m, diffusivity_m2_s, loss_per_s,
          ambient_K, initial_K, initial_modes_K=(), initial_error_K=0.,
          boundary_error_K=0., image_pairs=4):
    """Read a fixed internal point at the knots of a linear boundary history."""
    t, a, modes = [np.asarray(x, float) for x in (times_s, boundary_K, initial_modes_K)]
    if (t.ndim != 1 or len(t) < 2 or t[0] != 0 or not np.all(np.diff(t) > 0)
            or a.shape != t.shape or modes.ndim != 1
            or not all(np.isfinite(x).all() for x in (t, a, modes))):
        raise ValueError("need finite vectors, increasing times from zero and matching temperatures")
    L, d, alpha, gamma = length_m, position_m, diffusivity_m2_s, loss_per_s
    if (not 0 < d < L < math.inf or not 0 < alpha < math.inf or not 0 <= gamma < math.inf
            or not all(0 <= x < math.inf for x in (initial_error_K, boundary_error_K))
            or not all(math.isfinite(x) for x in (ambient_K, initial_K))
            or type(image_pairs) is not int or image_pairs < 1):
        raise ValueError("check fin position, material, temperatures, error bounds and image count")
    q = (np.arange(len(modes))+.5)*math.pi/L
    u = initial_K-ambient_K
    a = a-ambient_K
    slope = np.diff(a)/np.diff(t)
    boundary, start, radius = [], [], []
    for i, end in enumerate(t):
        ages = end-t[:i+1]
        y, uniform = 0., 1.
        for j in range(image_pairs):
            sign = (-1)**j
            for x in (2*j*L+d, (2*j+2)*L-d):
                m, p = _moments(ages, x, alpha, gamma)
                dm = -np.diff(m)
                y += sign*(a[1:i+1]@dm-slope[:i]@(-np.diff(p)-ages[1:]*dm))
                if end:
                    uniform -= sign*erfc(x/(2*math.sqrt(alpha*end)))
        # Bound absolute mass, not a signed series acting on changing data.
        tail = 0.
        if end:
            for x in (2*image_pairs*L+d, (2*image_pairs+2)*L-d):
                # erfc(x/sqrt(4 alpha t)) <= exp(-x²/(4 alpha t)).
                tail += math.exp(-x*x/(4*alpha*end))/(-math.expm1(-L*(x+L)/(alpha*end)))
        decay = math.exp(-gamma*end)
        boundary.append(float(y))
        start.append(float(decay*(u*uniform+(modes*np.sin(q*d))@np.exp(-alpha*q*q*end))))
        radius.append(float(tail*(max(abs(a[:i+1]))+abs(u)*decay)
                            + boundary_error_K + initial_error_K*decay))
    return dict(temperature_K=(ambient_K+np.array(boundary)+start).tolist(),
                boundary_rise_K=boundary, initial_rise_K=start, radius_K=radius)
