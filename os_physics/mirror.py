"""Normal-incidence optical path for an entire planar named mirror face."""
import numpy as np
from ._radiation import _SHAPE, _WEIGHTS
from .transfer import _edge_correction


def evaluate(points, triangles, motion, face, wavelength_m):
    """Area-weighted small-slope reflection, positive path away from source."""
    if type(wavelength_m) not in (float, int) or not np.isfinite(wavelength_m) or wavelength_m <= 0:
        raise ValueError("mirror wavelength_m must be positive")
    normal = np.zeros(3)
    axis = "xyz".index(face[0])
    normal[axis] = 1 if face[1] == "+" else -1
    ids = np.asarray(triangles)
    a, b, c = points[ids].transpose(1, 0, 2)
    areas = np.linalg.norm(np.cross(b-a, c-a), axis=1)/2
    weights = (areas[:, None]*_WEIGHTS).ravel()
    weights /= weights.sum()
    samples = (_SHAPE @ points[ids]).reshape(-1, 3)
    center = weights @ samples
    if np.ptp(points[ids] @ normal) > 64*np.finfo(float).eps*np.max(abs(points)):
        raise ValueError("mirror requires a planar reference face")
    d = np.asarray(motion["displacement_m"])
    sag = ((d[ids] @ normal) @ _SHAPE.T).ravel()
    if "mid_edges" in motion:
        correction = _edge_correction(ids, np.repeat(ids, len(_SHAPE), axis=0),
                                      np.tile(_SHAPE, (len(ids), 1)), d,
                                      motion["mid_edges"], motion["mid_displacement_m"])
        sag += correction @ normal
    path = -2*sag
    tangent = np.delete(samples-center, axis, axis=1)
    design = np.column_stack((np.ones(len(path)), tangent))
    root = np.sqrt(weights)
    fit, _, rank, _ = np.linalg.lstsq(root[:, None]*design, root*path, rcond=None)
    if rank < 3:
        raise ValueError("unresolved mirror plane, check face dimensions")
    residual = path-design @ fit
    rms = float(np.sqrt(weights @ (residual**2)))
    return dict(area_m2=float(areas.sum()), center_m=center.tolist(), normal=normal.tolist(),
                wavelength_m=wavelength_m, piston_m=float(fit[0]),
                path_gradient=np.insert(fit[1:], axis, 0.).tolist(),
                centered_rms_m=float(np.sqrt(weights @ ((path-weights @ path)**2))),
                residual_rms_m=rms, residual_rms_waves=rms/wavelength_m)
