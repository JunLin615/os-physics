"""Axial strip response in the xz plane before the opposite and mixed fronts."""
import argparse
import json
from functools import partial
from math import hypot, sqrt

import numpy as np

from .base_probe_arrival import ACC, TAU
from .base_probe_arrival_patch import average, narrow
from .base_probe_arrival_plane import line
from .base_probe_arrival_side import tensor
from .base_probe_arrival_volume import propagate

GATES_US = ((4673., 4673.4), (4673.5, 4673.7), (4680., 4690.))


def bound(radius, reference):
    """Trace per unit y length in plane strain, with the common x motion removed."""
    if not 0 < radius < .001 or not radius <= reference < .006-radius:
        raise ValueError("require disjoint active and central reference strips")
    gates = np.array(GATES_US)*1e-6
    first = hypot(.2, .044-radius)/sqrt(1920)
    limit = min(hypot(.2, .05-reference), hypot(.2, .027, .044-radius))/sqrt(1920)
    if gates.max() >= limit:
        raise ValueError("reference or mixed contribution can arrive inside gates")
    norm = sqrt(.5/radius+.5/reference)
    # Minimise 3 e_x^2 + 2 e_x e_z + 3 e_z^2 at fixed e_x.
    speed = sqrt((3-1/3)*640)
    c = sqrt(.02)*3250*sqrt(2/speed)*norm
    age = np.maximum(gates-first, 0.)
    return first, limit, c*(np.diff(age**4.5)/np.diff(gates)).ravel()/(2.5*3.5*4.5*TAU)


def study(cells=10, order=4, radius_um=10., reference_mm=2., extra=0):
    r, ref = radius_um*1e-6, reference_mm/1000
    first, limit, ceiling = bound(r, ref)
    _, mz, matrix, square = tensor(cells, order)
    mx = line(.2, 2*cells, order)[1][1:]
    mass = np.outer(mx, mz)

    def apply(u):
        return -(matrix @ u.ravel()).reshape(u.shape)

    a = average(cells, order, .056, r)
    b = average(cells, order, .05, ref)
    d = average(cells, order, .05, r)
    windows = partial(narrow, gates_us=GATES_US)
    values, error, count = propagate((apply, mass, sqrt(square)), np.array([a-b, a-d]),
                                     np.max(GATES_US)*1e-6, windows, extra, drives=ACC[:1])
    axial = values[0, :, :, 0]
    return dict(cells=[2*cells, cells], order=order, nodes=count, half_width_um=radius_um,
                reference_half_width_mm=reference_mm, gates_us=GATES_US,
                earliest_s=first, limit_s=limit, continuum_abs_upper_m=ceiling.tolist(),
                broad_m=axial[0].tolist(), narrow_m=axial[1].tolist(),
                polynomial_error_m=error.tolist(),
                error_floor_m=np.maximum(abs(axial)-ceiling-error[:, None], 0.).tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", type=int, default=10)
    parser.add_argument("--order", type=int, default=4)
    parser.add_argument("--extra", type=int, default=0)
    parser.add_argument("--radius-um", type=float, default=10.)
    parser.add_argument("--reference-mm", type=float, default=2.)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
