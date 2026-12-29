"""Diffuse exchange by the double contour integral for convex polyhedra."""
from functools import lru_cache
from math import atan2, hypot, log, pi

import numpy as np
from scipy.integrate import quad


def _edge(a, b, c, d):
    # Average log distance over two segments. Integrate the first one
    # analytically in arclength coordinates, leaving a 1D quadrature.
    length = np.linalg.norm(b-a)
    direction = (b-a)/length

    def average(t):
        delta = c-a+t*(d-c)
        x = delta @ direction
        h = np.linalg.norm(delta-x*direction)

        def primitive(s):
            return s*log(hypot(s, h)) - s + h*atan2(s, h) if s else 0.

        return (primitive(length-x)-primitive(-x))/length

    value, error = quad(average, 0, 1, epsabs=2e-12, epsrel=2e-12)
    if error > 1e-10 or not np.isfinite(value):
        raise ValueError("unresolved contour integral, check edge separation")
    return value


def factors(v, ids, groups, normals, area):
    vertices = v[np.unique(ids)]
    scale = np.linalg.norm(np.ptp(vertices, axis=0))
    p = (v-vertices[0])/scale
    for tri, normal in zip(ids, normals):
        if np.min(((vertices-v[tri[0]])/scale) @ normal) < -1e-12:
            raise ValueError("contour requires one convex cavity with inward faces")

    @lru_cache(None)
    def interaction(first, second):
        a, b = p[list(first)]
        c, d = p[list(second)]
        dot = (b-a) @ (d-c)
        if dot == 0:
            return 0.
        if first == second:
            # Integral of log |u-v| over the unit square is -3/2.
            return dot*(log(np.linalg.norm(b-a))-1.5)
        return dot*_edge(a,b,c,d)

    # Stokes applied at each surface gives integral log(r) dl_i.dl_j / 2pi.
    # A common length scale cancels on closed contours.
    loops = [[(tuple(sorted((a,b))), 1 if a < b else -1)
              for a,b in zip(row,np.roll(row,-1))] for row in ids]
    exchange = np.zeros((len(area), len(area)))
    for i, left in enumerate(loops):
        for j in range(i):
            if np.linalg.norm(np.cross(normals[i], normals[j])) < 1e-13 and normals[i] @ normals[j] > 0:
                continue
            total = sum(s*t*interaction(*sorted((u,w)))
                        for u,s in left for w,t in loops[j])
            value = total*scale**2/(2*pi)
            if value < -1e-11*min(area[groups[i]],area[groups[j]]):
                raise ValueError("unresolved negative contour exchange")
            exchange[groups[i],groups[j]] += max(0., value)
            exchange[groups[j],groups[i]] += max(0., value)
    raw = exchange/area[:,None]
    if np.max(abs(raw.sum(axis=1)-1)) > 1e-9:
        raise ValueError("unresolved contour closure, check mesh and aspect ratios")
    return raw
