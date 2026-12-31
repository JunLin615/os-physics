"""Discontinuous affine projection of shear on a translating material face."""
import numpy as np

from .overlap import TRIANGLE_RULE, _clip, _pairs, _shape


def project(old, shear, points, weights):
    """Integrate both first moments over retained overlap in upper material xy."""
    samples = points.reshape(-1, 3, 2)
    new = 2*samples-samples.mean(axis=1, keepdims=True)
    loads = np.zeros_like(new)
    retained = np.zeros((3, 2))
    area = 0.
    # Same rank test as contact_chart.sample_anchors for clipping slivers.
    source = np.linalg.matrix_rank(old[:, 1:]-old[:, :1]) == 2
    target = np.linalg.matrix_rank(new[:, 1:]-new[:, :1]) == 2
    old = old[source]
    new = new[target]
    ids = np.flatnonzero(target)
    if len(old) and len(new):
        inverse = np.linalg.inv(TRIANGLE_RULE)
        vertex = inverse @ shear.reshape(-1, 3, 2)[source]
        left = np.linalg.inv(old[:, 1:]-old[:, :1])
        right = np.linalg.inv(new[:, 1:]-new[:, :1])
        for i, j in _pairs(old, new):
            for da, triangle in _clip(old[i], new[j]):
                x = TRIANGLE_RULE @ triangle
                force = (da/3)*(_shape(old[i], left[i], x) @ vertex[i])
                loads[ids[j]] += _shape(new[j], right[j], x).T @ force
                retained[0] += force.sum(axis=0)
                retained[1:] += x.T @ force
                area += da
        # The three destination sample forces must reproduce the consistent
        # vertex loads. This matches all affine virtual displacements.
        loads = inverse.T @ loads
    force = loads.reshape(-1, 2)
    mapped = np.vstack([force.sum(axis=0), points.T @ force])
    return force/weights[:, None], dict(
        collapsed_source=int(sum(~source)), collapsed_target=int(sum(~target)),
        retained_m2=float(area), retained_N=retained[0].tolist(),
        retained_first_Nm=retained[1:].tolist(),
        error_N=(mapped-retained)[0].tolist(), error_first_Nm=(mapped-retained)[1:].tolist())
