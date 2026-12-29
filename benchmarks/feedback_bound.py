"""Exact-arithmetic Gauss truncation budget for the synthetic single-layer gauge."""
from math import exp, expm1, log, pi, sqrt

import numpy as np


def film_bound(layer, wavelength_nm, center_K, spread_K):
    """Complex continuation within a disk in temperature rise."""
    n = layer["n"] + center_K*layer["dn_dK"]
    h = layer["thickness_nm"]*(1+center_K*layer["expansion_per_K"])
    dn = spread_K*abs(layer["dn_dK"])
    dh = spread_K*abs(layer["thickness_nm"]*layer["expansion_per_K"])
    if not (n > dn and abs(1-n) > dn and h > dh):
        raise ValueError("film continuation may reach an index match or zero thickness")
    g = (abs(1-n)+dn)/(1+n-dn)
    factor = 4*pi/wavelength_nm
    phase = factor*(n*dh+h*dn+dn*dh)
    if not (phase < 2 and abs(1-np.exp(1j*factor*n*h)) > expm1(phase)
            and g*g*exp(phase) < 1):
        raise ValueError("film continuation may reach a null or pole")
    return g*(1+exp(phase))/(1-g*g*exp(phase))


def geometry(vertices, face, motion, radius, deformed):
    """Bounds for z motion and deformed area along complex centroid rays."""
    # P2 displacement is b.T U b in barycentric coordinates b.
    u = np.asarray(motion["displacement_m"])[face]
    control = np.empty((3, 3, 3))
    control[np.arange(3), np.arange(3)] = u
    edges = {tuple(sorted(pair)): np.asarray(v) for pair, v in
             zip(motion["mid_edges"], motion["mid_displacement_m"])}
    for i, j in ((0, 1), (1, 2), (2, 0)):
        mid = edges[tuple(sorted((face[i], face[j])))]
        control[i, j] = control[j, i] = 2*mid-(u[i]+u[j])/2
    rays = np.eye(3)-1/3
    z = control[:, :, 2]
    linear = 2*np.max(abs(rays @ z.mean(axis=1)))
    quadratic = np.max(abs(rays @ z @ rays.T))
    height = radius*linear+radius**2*quadratic
    if not deformed:
        return height, 1.
    a, b = vertices[1:]-vertices[0]
    variation = []
    for mat in 2*(control[1:]-control[0]):
        variation.append(np.linalg.norm(mat.mean(axis=0))
                         +radius*np.linalg.norm(rays @ mat, axis=1).max())
    da, db = variation
    eta = (np.linalg.norm(a)*db+np.linalg.norm(b)*da+da*db)/np.linalg.norm(np.cross(a, b))
    if not 2*eta+eta**2 < 1:
        raise ValueError("deformed area continuation may vanish")
    return height, 1+eta


def allowance(order, radius, weight, waist_m, vertices, face, motion, deformed,
              delta_K, layer, wavelength_nm, *, temperature_K=None, axial_m=None):
    """Absolute bound for each normalized integral, excluding roundoff."""
    if not (1 < radius < np.inf and 0 < weight < np.inf and type(order) is int and order >= 3):
        raise ValueError("need radius > 1, positive quadrature weight and order >= 3")
    center = np.mean(delta_K)
    spread = radius*max(abs(delta_K-center))
    if temperature_K is not None:
        t = np.asarray(temperature_K, float)
        if t.shape != (3,) or not np.isfinite(t).all():
            raise ValueError("need three finite vertex temperature changes")
        # u in [-1,1], independent of the complex spatial ray coordinate.
        spread += abs(t.mean()) + radius*max(abs(t-t.mean()))
    film = film_bound(layer, wavelength_nm, center, spread)
    height, area = geometry(vertices, face, motion, radius, deformed)
    if axial_m is not None:
        z = np.asarray(axial_m, float)
        if z.shape != (6,) or not np.isfinite(z).all():
            raise ValueError("need six finite axial changes")
        # The pupil measure stays fixed. Only the path phase varies.
        dz = np.outer(z, [0., 0., 1.])
        perturbation = dict(displacement_m=dz[:3], mid_edges=[[0, 1], [1, 2], [2, 0]],
                            mid_displacement_m=dz[3:])
        height += geometry(vertices, [0, 1, 2], perturbation, radius, False)[0]
    # Any real beam-center shift leaves the imaginary part unchanged.
    # |exp(-z.z)| <= exp(Im(z).Im(z)) for complex vector z.
    gaussian = 0. if waist_m is None else radius**2*np.max(
        np.sum(((vertices-vertices.mean(axis=0))/waist_m)**2, axis=1))
    phase = 4*pi*height/(wavelength_nm*1e-9)
    # Degree 2n-2 is exact before taper and one vertex factor. Truncate
    # the ray Taylor series after 2n-4. Both positive rules have mass 1.
    log_bound = (log(4*area*max(1., film))+gaussian+phase
                 -(2*order-3)*log(radius)-log(1-1/radius)-log(weight))
    if not -700 < log_bound < 700:
        raise ValueError("truncation estimate outside numerical range")
    return exp(log_bound)
