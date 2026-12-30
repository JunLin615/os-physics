"""Superpose stress-free axial ramp extension on a discrete loaded stop."""
import argparse
import json

import numpy as np

from benchmarks.stop_footprint import geometry
from benchmarks.stop_gradient import replay
from benchmarks.stop_ramp import slab
from benchmarks.stop_volume import projection


def coefficients(times, modes):
    """Coefficients of 1, -20u(1-u), sin(n pi u) on the normalized axis."""
    if type(modes) is not int or modes < 1:
        raise ValueError("positive mode count required")
    wave = np.pi*np.arange(1, 2*modes, 2)
    transient = 160/wave**3*np.exp(-times[:, None]*wave**2/40)
    transient[times == 0] = 0.
    return np.column_stack((times, times != 0, transient))


def moments(state):
    """Spatial means of T and T squared for any interpolated coefficient vector."""
    t, p, *terms = state
    c = np.asarray(terms)
    wave = np.pi*np.arange(1, 2*len(c), 2)
    lag = -10*p/3 + c @ (2/wave)
    square = 400*p*p/30 - 160*p*(c @ (1/wave**3)) + .5*(c @ c)
    return t+lag, t*t+2*t*lag+square


def study(axial=2, steps=16, gap_m=428e-9, modes=128, order=8, tolerance_s=1e-6,
          width=1, layers=1, depth=0):
    if any(type(n) is not int or n < 1 for n in (axial, steps)):
        raise ValueError("positive mesh and time counts required")
    s = geometry(width, layers, depth, axial)
    s["stops"][0]["gap_m"] = gap_m
    times = np.linspace(0., 10., steps+1)
    x, force = projection(s, order)
    values = slab(x, times, modes)
    volume = replay(s, times, values, tolerance_s, thermal_force=force)
    # A spatially constant 1 K rise produces exactly 15.5 microstrain.
    # P1 reproduces this uniform axial extension. Scaling that load to
    # the integrated strain preserves all end-plane free displacements.
    unit = force(np.ones_like(x))/15.5e-6

    def equivalent(state):
        mean, square = moments(state)
        return unit*(17.5e-6*mean-2e-6*square)

    states = coefficients(times, modes)
    reference = replay(s, times, states, tolerance_s, thermal_force=equivalent)
    for interval, state in zip(reference["intervals"], states[1:]):
        # The modal coefficients are not temperature samples.
        del interval["end_rise_K"]
        mean, square = moments(state)
        interval.update(mean_rise_K=mean, mean_square_rise_K2=square,
                        axial_extension_m=.02*(17.5e-6*mean-2e-6*square))
    def peak(row):
        return row["detached_maxima"][0]["critical_gap_m"]

    return dict(width=width, layers=layers, depth=depth, order=order, modes=modes,
                tolerance_s=tolerance_s, volume=volume, extension=reference,
                volume_minus_extension_m=peak(volume)-peak(reference))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--axial", type=int, default=2)
    parser.add_argument("--steps", type=int, default=16)
    parser.add_argument("--shape", type=int, nargs=2, default=[1, 1])
    parser.add_argument("--depth", type=int, default=0)
    parser.add_argument("--gap-nm", type=float, default=428.)
    args = parser.parse_args()
    print(json.dumps(study(args.axial, args.steps, args.gap_nm*1e-9,
                           width=args.shape[0], layers=args.shape[1], depth=args.depth),
                     allow_nan=False))
