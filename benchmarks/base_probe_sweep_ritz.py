"""Independent global polynomial and rotation checks of a translated aperture."""
import argparse
import json

import numpy as np

from .base_probe_residues import ramp
from .base_probe_ritz import problem, product, trace
from .base_probe_ritz_clock import allowances


def endpoint(p, slopes):
    y, z = [trace(p, a, b, a, b, slope)[0]
            for (a, b), slope in zip(((.07, .09), (.01, .03)), slopes, strict=True)]
    return np.kron([0., 0., 1.], product(np.full(2*p, 2.), y, z))


def components(square, modes, times, decay, tau, windows, delays):
    """Integrate the two base inputs separately, without using the log reader."""
    # Only the first polynomial of each component has nonzero mean.
    x = np.interp(times, [0., .011, .04, .1], [0., -.2, 0., 0.])
    z = np.interp(times, [0., .007, .02, .1], [0., 1., 0., 0.])
    loads = -2.4*np.stack((x, z))[:, :, None]*modes[[0, 2*len(square)//3], None, :]
    slopes = np.diff(loads, axis=1)/np.diff(times)[None, :, None]
    jumps = np.diff(slopes, axis=1, prepend=np.zeros_like(slopes[:, :1]))
    gate = windows[None]+delays[:, None, None]
    area = np.zeros((2, gate.size, len(square)))
    for start, jump in zip(times[:-1], jumps.transpose(1, 0, 2), strict=True):
        response = ramp(np.maximum(gate.ravel()-start, 0.), square, decay, tau)
        area += jump[:, None, :]*response
    area = area.reshape(2, *gate.shape, len(square))
    return loads, (area[:, :, :, 1]-area[:, :, :, 0])/np.diff(windows)


def study(p, cells=4, graded=True):
    if type(cells) is not int or cells < 1:
        raise ValueError("positive number of delay intervals required")
    slopes = (1., 1.) if graded else (0., 0.)
    meta, square, start, force, times, decay, tau, modes = problem(
        p, (.01, .03, .07, .09), slopes, return_modes=True)
    end = endpoint(p, slopes) @ modes
    rotated = endpoint(p, -np.asarray(slopes)) @ modes
    windows = np.array(meta["windows_s"]+[[.03, .04]])
    offsets = np.linspace(-50.e-6, 50.e-6, cells+1)
    loads, means = components(square, modes, times, decay, tau, windows, offsets)
    error = abs(loads.sum(0)-force).max()
    if error > 1.e-10:
        raise ArithmeticError("drive or basis convention mismatch")
    # Rotate by pi around x through the cross-section center. Under
    # x drive the z reading negates. Under z drive the two signs cancel.
    defect = means @ rotated-np.array([-1., 1.])[:, None, None]*(means @ start)
    delta = end-start
    motion = means @ delta
    width, step = np.diff(windows).ravel(), np.diff(offsets).max()

    def bounds(values, drive):
        radius = allowances(square, delta, drive, width, step).sum(1)
        return np.stack((values.min(0)-radius, values.max(0)+radius), axis=1).tolist()

    return dict(p=p, count=len(square), graded=graded, cells=cells,
                input_check=float(error), rotation_defect_m=abs(defect).max((1, 2)).tolist(),
                x_drive_m=bounds(motion[0], loads[0]), z_drive_m=bounds(motion[1], loads[1]),
                combined_m=bounds(motion.sum(0), loads.sum(0)),
                endpoint_samples_m=motion.sum(0)[[0, -1]].tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--degrees", nargs="+", type=int, default=[2, 3, 4, 5])
    parser.add_argument("--cells", type=int, default=4)
    parser.add_argument("--uniform", action="store_true")
    args = parser.parse_args()
    for p in args.degrees:
        print(json.dumps(study(p, args.cells, not args.uniform), allow_nan=False), flush=True)
