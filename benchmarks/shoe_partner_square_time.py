"""Resolve reset-minus-carried directly in time on a translating square."""
import argparse
import json

import numpy as np
from scipy.integrate import solve_ivp

from os_physics import mesh
from .shoe_partner_square import CAP, GAUSS, L, YIELD, _weights, motion
from .shoe_partner_temperature import layout


def _shape(y, z):
    return np.array([L-max(y, z), max(y-z, 0.), max(z-y, 0.), min(y, z)])/L


def conductance(u):
    """P1 jump form, split at both diagonals in the common footprint."""
    G = np.zeros((8, 8))
    for y in u+(L-u)*GAUSS:
        for a, b in [(0., y-u), (y-u, y), (y, L)]:
            for z in a+(b-a)*GAUSS:
                jump = np.r_[_shape(y, z), -_shape(y-u, z)]
                G += (1e4*(L-u)*(b-a)/4)*np.outer(jump, jump)
    return G


def extra(distance, u):
    """J/m in the returning sliver that slides only under the reset law."""
    a = u+YIELD
    width = max(0., min(distance-a, YIELD))
    return CAP*L*width/2*sum(np.r_[_weights(y), _weights(y-u)] for y in a+width*GAUSS)


def study(distance=.002, share=.8723134332533325, method="DOP853", rtol=1e-9, depth=1,
          skin=None, mirror=False):
    if (not 0. < distance <= L or not 0. <= share <= 1. or not 1e-12 <= rtol < 1.
            or method not in ("DOP853", "Radau")):
        raise ValueError("invalid distance, heat share, tolerance or method")
    if type(depth) is not int or depth < 1:
        raise ValueError("positive shoe depth count required")
    rows = motion(distance, "reset")
    shape = [depth, 1, 1]
    if type(mirror) is not bool or (skin is not None and (depth%2 or not 0. < skin < .02)):
        raise ValueError("boolean mirror and even depth with skin in (0, .02) m required")
    fractions = None
    if skin is not None:
        edge = 1.-skin/.02
        fractions = dict(x=np.r_[np.linspace(0., edge, depth//2+1),
                                 np.linspace(edge, 1., depth//2+1)[1:]])
    grid = mesh.solve(shape, [.02, L, L], "shoe", axis_fractions=fractions)
    if mirror:
        # Change only connectivity on the same monotonically stretched
        # grid. No geometric symmetry of graded x coordinates is assumed.
        reference = mesh.solve(shape, [.02, L, L], "shoe", mirror_axes="x")
        for key in ("tetrahedra", "faces"):
            grid[key] = reference[key]
    nodes = np.unique(grid["faces"]["x+"]).tolist()
    for row in rows:
        row.update(shape=shape, nodes=nodes)
    x, _, C, K, ids = layout(rows, grid=grid)
    n = len(x)
    # Normalized return time, split at both changes of the extra strip.
    def rhs(t, state):
        u = (1-t)*distance
        G = conductance(u)
        T = state[:-2]
        flow = .001*(G @ T[ids])
        Q = distance*extra(distance, u)*np.repeat([share, 1-share], 4)
        power = -.001*(K @ T)
        power[ids] += Q-flow
        return np.r_[power/C, flow[:4].sum(), Q.sum()]

    state = np.zeros(len(C)+2)
    cuts = sorted({0., min(1., YIELD/distance), min(1., 2*YIELD/distance), 1.})
    evaluations = 0
    for a, b in zip(cuts, cuts[1:]):
        sol = solve_ivp(rhs, (a, b), state, method=method, rtol=rtol,
                        atol=rtol*np.r_[np.full(len(C), 1e-8), 1e-12, 1e-9])
        if not sol.success:
            raise ArithmeticError(sol.message)
        state = sol.y[:, -1]
        evaluations += sol.nfev
    T, out, work = state[:-2], state[-2], state[-1]
    return dict(depth=depth, skin_m=skin, mirror=mirror,
                surface_spacing_m=float(x[nodes[0], 0]-x[nodes[0]-1, 0]),
                distance_m=distance, share=share, method=method, rtol=rtol,
                evaluations=evaluations, reset_minus_carried=dict(
                    end_K=T.tolist(), work_J=float(work), shoe_out_J=float(out),
                    shoe_defect_J=float(C[:n] @ T[:n]+out-share*work),
                    total_defect_J=float(C @ T-work)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--skin", type=float, help="place half the layers in this surface depth (m)")
    parser.add_argument("--mirror", action="store_true", help="reflect upper half x connectivity")
    parser.add_argument("--depth", type=int, default=1)
    parser.add_argument("--distance", type=float, default=.002)
    parser.add_argument("--share", type=float, default=.8723134332533325)
    parser.add_argument("--method", choices=["DOP853", "Radau"], default="DOP853")
    parser.add_argument("--rtol", type=float, default=1e-9)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
