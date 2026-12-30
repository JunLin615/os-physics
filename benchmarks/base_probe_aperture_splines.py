"""Enforce derivative continuity in z before solving all coupled elastic modes."""
from functools import partial
import json

import numpy as np
from scipy.sparse import csr_matrix, eye, kron

from .base_probe_aperture_position import boxes
from .base_probe_aperture_vertical import check, controls
from .base_probe_cubic import aperture, assemble, tip
from .base_probe_gate_holdout import request


def spline(continuity):
    """Nodal embedding of two cubic pieces joined at the origin."""
    if type(continuity) is not int or continuity not in (0, 1, 2, 3):
        raise ValueError("integer continuity 0 through 3 required")
    z = np.linspace(-1., 1., 7)
    columns = [z**k for k in range(4)]
    columns.extend(np.maximum(z, 0.)**k for k in range(continuity+1, 4))
    return np.linalg.qr(np.column_stack(columns))[0]


def study(continuity, divisions=2):
    data = request(False)
    probe = data["relative_probes"]["side"]
    segments = [z for _, z in boxes(12., 2)]
    p = 4
    # Three components, twelve unclamped x stations, seven y stations.
    Z = kron(eye(3*12*7), csr_matrix(spline(continuity)), format="csr")
    mass, stiffness, load = assemble(2, 3)
    forms = Z.T @ (mass @ Z), Z.T @ (stiffness @ Z), Z.T @ load
    measure = partial(tip, 2, 3, probe["axis"])

    def rows(vertex, width):
        return controls(measure, p, segments, vertex, width) @ Z

    modes, = aperture(data, forms, rows)
    out = check(data, probe, modes, segments, p, divisions, "Q3", 2)
    return dict(out, continuity_z=continuity, modes=Z.shape[1])


if __name__ == "__main__":
    for continuity in range(4):
        print(json.dumps(study(continuity), allow_nan=False), flush=True)
