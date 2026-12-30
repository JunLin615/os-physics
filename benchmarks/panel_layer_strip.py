"""Separate finite detector depth, source thickness and thermal grid errors on the strip."""
import argparse
import json

import numpy as np

from benchmarks.panel_strip import step
from os_physics import solve

STRIP = (.55, .95)
TIMES = (.01, .055, .1)


def layer(t, source, detector, axial=2048, transverse=128):
    """Continuous linear y flux. Thicknesses are fractions of the 10 mm length."""
    if not 0 <= t <= .1:
        raise ValueError("use the heating phase")
    return _project(source, detector, axial, transverse, lambda lam: -np.expm1(-.1*t*lam))


def _project(source, detector, axial, transverse, gain):
    """Modal steady amplitudes weighted by a gain bounded by unity."""
    if not 0 <= source <= 1 or not 0 <= detector <= 1:
        raise ValueError("use thickness fractions in [0,1]")
    if min(axial, transverse) < 1:
        raise ValueError("require positive mode counts")
    y, weights = _strip_weights(transverse)
    modes = np.arange(axial)+.5
    lam = y[:, None]**2+(np.pi*modes)**2
    # The signs of the half-integer sine basis at x=L cancel between
    # source and sensor. A uniform outer layer adds one sinc per average.
    shape = np.sinc(source*modes)*np.sinc(detector*modes)
    response = 2*.01/10*(gain(lam)/lam) @ shape
    radius = _radius(source, detector, axial, transverse, weights)
    return dict(rise_K=float(weights @ response), radius_K=radius)


def _strip_weights(transverse):
    lo, hi = STRIP
    # Odd lateral cosines. Mean over the strip and heat-flux coefficients.
    y = np.pi*np.arange(1., transverse+1, 2.)
    mean = (np.sin(hi*y)-np.sin(lo*y))/((hi-lo)*y)
    weights = -4*2e6*.01*mean/y**2
    return y, weights


def _radius(source, detector, axial, transverse, weights, *, parseval=False):
    lo, hi = STRIP
    # Dropped axial terms decay at least as 1/(j+1/2)^2. Each nonzero
    # thickness adds another inverse power. Sum by a midpoint integral.
    layers = [f for f in (source, detector) if f]
    power = 1+len(layers)
    tail_x = 2*.01/10*abs(weights).sum()/(np.pi**2*power*axial**power*np.prod(np.pi*np.array(layers)))
    # |sinc| <= 1. Use the full surface steady impedance <= L/(k*y).
    tail_y = 8*2e6*.01**2/(3*10*np.pi**4*(hi-lo)*transverse**3)
    if parseval and source and detector:
        # Cauchy-Schwarz for the two layers in the fixed/free sine basis.
        # Bound omitted lateral indices by all integers > transverse.
        cap = 8*2e6*.01**2/(4*10*np.pi**5*(hi-lo)*np.sqrt(source*detector)*transverse**4)
        tail_y = min(tail_y, cap)
    return float(tail_x+tail_y)


def model(nx, ny, modes=64, cells=1):
    if min(nx, ny, modes, cells) < 1 or cells > nx:
        raise ValueError("require positive counts with cells <= nx")
    dx, dy = .01/nx, .01/ny
    q = np.zeros((ny, nx))
    q[:, -cells:] = 2e6*((np.arange(ny)[:, None]+.5)*dy-.005)/(cells*dx)
    grid = dict(shape=[nx, ny, 1], spacing_m=[dx, dy, .01], frame="bench",
                k_W_mK=10., capacity_J_m3K=1e6, generation_W_m3=q.ravel().tolist(),
                faces={"x-": dict(temperature_K=300.)})
    box = dict(frame="bench", low_m=[.01-cells*dx, .0055, 0.], high_m=[.01, .0095, .01],
               modes_xyz=[modes, modes, modes])
    return dict(kind="thermal", grid=grid, times_s=[0., *TIMES], initial_K=[300.]*(nx*ny),
                integrator="sparse_exponential", grid_probes=dict(strip=box),
                metadata=dict(source="Synthetic signed strip heating, equal source and sensor depth"))


def study(nx=16, ny=20, modes=64, cells=1):
    data = model(nx, ny, modes, cells)
    result = solve(data)["grid_probes"]["strip"]
    rows = []
    for i, t in enumerate(TIMES, 1):
        surface, radius = step(t, STRIP, modes=128)
        rows.append(dict(time_s=t, surface_K=surface, surface_radius_K=radius,
                         detector_only=layer(t, 0., cells/nx), both=layer(t, cells/nx, cells/nx),
                         staircase_K=result["series"]["history_rise_K"][i],
                         staircase_radius_K=result["series"]["history_radius_K"][i],
                         grid_K=result["history_K"][i]-300))
    return dict(nx=nx, ny=ny, modes=modes, cells=cells, samples=rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--nx", type=int, default=16)
    p.add_argument("--ny", type=int, default=20)
    p.add_argument("--modes", type=int, default=64)
    p.add_argument("--cells", type=int, default=1)
    p.add_argument("--emit", action="store_true")
    a = p.parse_args()
    print(json.dumps((model if a.emit else study)(a.nx, a.ny, a.modes, a.cells), allow_nan=False))
