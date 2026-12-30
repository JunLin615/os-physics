"""Reflect the motion, sensors and vertical knot sequence together."""
from functools import partial
import json

import numpy as np

from .base_probe_aperture_knots import assemble, basis, paths, tip
from .base_probe_aperture_vertical import controls
from .base_probe_gate_holdout import request
from .base_probe_witness import CASES


def reflection(nx, ny, nz):
    """Permutation and sign for Cartesian components stacked over tensor nodes."""
    size = 3*nx*ny*nz
    order = np.arange(size).reshape(3, nx, ny, nz)[..., ::-1].ravel()
    signs = np.repeat([1., 1., -1.], nx*ny*nz)
    return order, signs


def sensor(spline, axis, segments, reflected):
    direction = np.array([1., 1., -1.]) if reflected else np.ones(3)
    observe = partial(tip, spline, direction*axis)

    def measure(vertex, width):
        y, z = vertex
        return observe((y, 100-z if reflected else z), width)

    return sum(controls(measure, 4, segments, CASES[name][1], 4)
               -controls(measure, 4, segments, CASES[name][1], 0) for name in ("A", "B"))


def study(knots=(25, 50, 50)):
    original = basis(knots)
    mirror = basis([100-k for k in knots[::-1]])
    mass, stiffness, load = assemble(original)
    m, k, f = assemble(mirror)
    order, signs = reflection(12, 7, 7)
    data = request(False)
    axis = data["relative_probes"]["side"]["axis"]
    drive = np.asarray(data["base_m_s2"])*[0., -1., 1.]
    segments = paths([*knots, *(100-k for k in knots)])
    row = sensor(original, axis, segments, False)
    reflected = sensor(mirror, axis, segments, True)
    same = sensor(mirror, axis, segments, False)

    def relative(a, b):
        return float(abs(a-b).max()/abs(a).max())

    def transform(a):
        return signs[:, None]*a[np.ix_(order, order)]*signs

    def compare(projected):
        a = row.reshape(len(segments), 9, -1)
        b = (projected[:, order]*signs).reshape(a.shape)
        return dict(values=relative(a[:, :5], b[:, :5]), slopes=relative(a[:, 5:], b[:, 5:]))

    return dict(knots_mm=knots,
                mass=relative(mass, transform(m)),
                stiffness=relative(stiffness, transform(k)),
                loading=relative(load, f[order]*signs[:, None]*[1., 1., -1.]),
                drive=relative(drive @ load.T, (drive*[1., 1., -1.]) @ f[order].T*signs),
                sensor=compare(reflected),
                fixed_coordinates=compare(same))


if __name__ == "__main__":
    print(json.dumps(study(), allow_nan=False))
