"""Independent 2D cell-centred cooling of the free_shoe synthetic block."""
import argparse
import json

import numpy as np
from scipy.optimize import brentq
from scipy.sparse import diags, eye, kron
from scipy.sparse.linalg import expm_multiply


def laplace(n, spacing):
    difference = diags([-1., 1.], [0, 1], shape=(n-1, n))
    return (difference.T @ difference)/spacing**2


def cooling(nx, ny, uniform=False):
    """Heat to bath in one second, z-invariant continuum, SI units."""
    dx, dy = .02/nx, .01/ny
    capacity, conductivity = 1e6, 10.
    # Flux-free exterior except on x+. Integrate the positive ramp over
    # each boundary segment before putting half a cell in series.
    primitive = 1e4*np.maximum(np.linspace(0., 1., ny+1)-.37, 0.)**2
    h = np.diff(primitive)*ny
    if uniform:
        h[:] = h.mean()
    sink = np.zeros((nx, ny))
    sink[-1] = h/(1+h*dx/(2*conductivity))/dx
    operator = conductivity*(kron(laplace(nx, dx), eye(ny))
                             + kron(eye(nx), laplace(ny, dy))) + diags(sink.ravel())
    rise = expm_multiply(-operator/capacity, np.full(nx*ny, 10.))
    return float(np.sum(10.-rise)*capacity*dx*dy*.01)


def uniform_slab():
    """One insulated end, the other with Bi = h L/k, 1 s Fourier number .025."""
    bi = 3969*.02/10
    remaining = 0.
    for n in range(20):
        root = brentq(lambda u: u*np.tan(u)-bi, n*np.pi, (n+.5)*np.pi-1e-10)
        mean = np.sin(root)/root
        norm = .5+np.sin(2*root)/(4*root)
        remaining += mean**2/norm*np.exp(-.025*root**2)
    return 20*(1-remaining)


def refined(ny):
    """Hold travel on x+ while adding y nodes, without constraining T."""
    if __package__:
        from .free_shoe import case
    else:
        from free_shoe import case
    data = case(16, 8, 1)
    data["parts"]["bar"]["shape"][1] = ny
    for i in range(1, ny):
        for z in (0, 1):
            data["anchors"][f"drive_{i}_{z}"] = dict(
                part="bar", point_m=[.02, .01*i/ny, .01*z],
                displacement_m=[1e-5*i/ny, None, None])
    return data


def study(target_J):
    if not np.isfinite(target_J) or target_J <= 0:
        raise ValueError("give a finite positive heat removal target in J")
    for nx, ny in [(16, 16), (32, 16), (64, 16), (64, 32), (64, 64), (128, 64)]:
        local = cooling(nx, ny)
        uniform = cooling(nx, ny, True)
        yield dict(nx=nx, ny=ny, local_J=local, uniform_J=uniform,
                   local_margin_J=local-target_J, uniform_margin_J=uniform-target_J,
                   uniform_error_J=uniform-uniform_slab())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--target-J", type=float, required=True)
    args = parser.parse_args()
    from os_physics import solve
    for row in study(args.target_J):
        print(json.dumps(row))
    for ny in (1, 2, 4, 8):
        fields = solve(refined(ny))["fields"]
        heat = sum(item["stop_feedback"]["heat_J"] for item in fields["intervals"])
        print(json.dumps(dict(p1_ny=ny, heat_J=heat, margin_J=heat-args.target_J)))
