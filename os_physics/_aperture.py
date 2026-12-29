"""Independent Gaussian ray-power coordinates truncated by a rectangular window."""
import numpy as np
from scipy.special import ndtr, ndtri


def _axis(center, sigma, lo, hi, u):
    # Reflect right-tail windows to avoid subtracting two numbers near one.
    sign = -1. if center < lo else 1.
    a,b = sorted((sign*(lo-center)/sigma, sign*(hi-center)/sigma))
    mass = ndtr(b)-ndtr(a)
    if not mass > 0:
        raise ValueError("unresolved aperture mass, check beam center and scale")
    q = ndtr(a)+mass*u
    if q.min() <= 0 or q.max() >= 1:
        raise ValueError("unresolved Gaussian quantiles, check truncation and order")
    nodes = center+sign*sigma*ndtri(q)
    if np.any(nodes < lo) or np.any(nodes > hi) or np.unique(nodes).size != len(nodes):
        raise ValueError("unresolved aperture coordinates")
    centroid = center+sign*sigma*(np.exp(-a*a/2)-np.exp(-b*b/2))/(np.sqrt(2*np.pi)*mass)
    return nodes, mass, centroid


def gaussian(origin, size, center_m, sigma_m, order):
    center = np.asarray(center_m,float)
    sigma = np.asarray(sigma_m,float)
    if (center.shape != (2,) or sigma.shape != (2,) or not np.isfinite([center,sigma]).all()
            or min(sigma) <= 0 or type(order) is not int or order < 2):
        raise ValueError("need xy center_m, positive xy sigma_m and integer order >= 2")
    points, weights = np.polynomial.legendre.leggauss(order)
    axes = [_axis(c,s,o,o+l,(points+1)/2) for c,s,o,l in zip(center,sigma,origin,size)]
    xy = np.array(np.meshgrid(axes[0][0],axes[1][0])).reshape(2,-1).T
    weights = np.outer(weights,weights).ravel()/4
    mass = float(axes[0][1]*axes[1][1])
    if mass == 0:
        raise ValueError("unresolved joint aperture mass")
    mean = np.array([axis[2] for axis in axes])
    return xy, weights, dict(through_fraction=mass, clipped_fraction=1-mass,
                             centroid_m=mean.tolist(), centroid_error_m=(weights@xy-mean).tolist(),
                             conditional_weights=weights.tolist())
