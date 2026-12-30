"""Moving square on the fully covered horizontal platen test path."""
import json

import numpy as np

from os_physics.overlap import _clip, _shape


def moments(x, faces, left, right, width, dt):
    """Integrate jump outer products times both load and temperature hats."""
    if not width > 0 or left[1] != right[1] or left[0] == right[0]:
        raise ValueError("positive square and horizontal stroke required")
    corners = width/2*np.array([[-1, -1], [1, -1], [1, 1], [-1, 1]])
    delta = right-left
    lower = np.minimum(left, right)-width/2
    upper = np.maximum(left, right)+width/2
    result = np.zeros((2, 2, len(x)+1, len(x)+1))
    rule, weights = np.polynomial.legendre.leggauss(4)
    for ids in np.array(faces):
        tri = x[ids]
        if np.any(tri.min(axis=0) >= upper) or np.any(tri.max(axis=0) <= lower):
            continue
        inv = np.linalg.inv(tri[1:]-tri[0])
        # Topology can change when a vertical edge reaches a triangle
        # vertex or a square corner reaches a non-horizontal edge.
        cuts = list(tri[:, 0])
        for a, b in zip(tri, np.roll(tri, 1, axis=0)):
            if a[1] != b[1]:
                for y in (lower[1], upper[1]):
                    t = (y-a[1])/(b[1]-a[1])
                    if 0 < t < 1:
                        cuts.append(a[0]+t*(b[0]-a[0]))
        crossings = (np.array(cuts)[:, None]+[-width/2, width/2]-left[0])/delta[0]
        knots = np.unique(np.r_[0., crossings[(crossings > 0) & (crossings < 1)], 1.])
        index = np.r_[0, ids+1]
        for lo, hi in zip(knots, knots[1:]):
            half = (hi-lo)/2
            for t, w in zip((hi+lo)/2+half*rule, weights):
                local = np.zeros((4, 4))
                for area, vertices in _clip(left+t*delta+corners, tri):
                    jump = np.column_stack((np.ones(3), -_shape(tri, inv, vertices)))
                    local += area/12*(jump.T @ jump+np.outer(jump.sum(axis=0), jump.sum(axis=0)))
                hats = np.array([1-t, t])
                result[:, :, index[:, None], index] += (
                    dt*half*w/width**2*np.outer(hats, hats)[:, :, None, None]*local)
    if not np.allclose(result[:, :, 0, 0], dt/6*np.array([[2., 1.], [1., 2.]]), rtol=1e-11, atol=0):
        raise ArithmeticError("unresolved square coverage")
    return result


if __name__ == "__main__":
    from .platen_feedback import run

    for n, steps in ((4, 8), (8, 8), (8, 16), (8, 32)):
        print(json.dumps(run(n, steps, width_m=.002, clipped=True), allow_nan=False), flush=True)
