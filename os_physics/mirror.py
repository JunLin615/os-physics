"""Normal-incidence optical path for an entire planar named mirror face."""
import numpy as np
from ._radiation import _SHAPE, _WEIGHTS
from .transfer import _edge_correction, _project
from ._aperture import gaussian as beam_grid


def evaluate(points, triangles, motion, face, wavelength_m, gaussian=None):
    """Area-weighted small-slope reflection, positive path away from source."""
    if type(wavelength_m) not in (float, int) or not np.isfinite(wavelength_m) or wavelength_m <= 0:
        raise ValueError("mirror wavelength_m must be positive")
    normal = np.zeros(3)
    axis = "xyz".index(face[0])
    normal[axis] = 1 if face[1] == "+" else -1
    ids = np.asarray(triangles)
    a, b, c = points[ids].transpose(1, 0, 2)
    areas = np.linalg.norm(np.cross(b-a, c-a), axis=1)/2
    if np.ptp(points[ids] @ normal) > 64*np.finfo(float).eps*np.max(abs(points)):
        raise ValueError("mirror requires a planar reference face")
    extra = {}
    if gaussian is None:
        weights = (areas[:,None]*_WEIGHTS).ravel()
        weights /= weights.sum()
        samples = (_SHAPE @ points[ids]).reshape(-1,3)
        vertices = np.repeat(ids,len(_SHAPE),axis=0)
        shape = np.tile(_SHAPE,(len(ids),1))
    else:
        footprint = np.delete(points[ids.ravel()],axis,axis=1)
        origin = footprint.min(axis=0)
        size = np.ptp(footprint,axis=0)
        if not np.isclose(size.prod(),areas.sum(),rtol=1e-10,atol=0):
            raise ValueError("Gaussian mirror requires a filled axis-aligned rectangle")
        xy,weights,aperture = beam_grid(origin,size,**gaussian)
        samples = np.insert(xy,axis,a[0,axis],axis=1)
        tol = 128*np.finfo(float).eps*np.max(abs(points))
        vertices,shape,report = _project(samples,points,ids,tol)
        if report["uncovered_indices"]:
            raise ValueError("uncovered Gaussian mirror quadrature points")
        aperture.update(max_distance_m=report["max_distance_m"],axes="xyz".replace(face[0],""))
        extra["aperture"] = aperture
    center = weights @ samples
    d = np.asarray(motion["displacement_m"])
    sag = np.einsum("ij,ij->i",shape,d[vertices] @ normal)
    if "mid_edges" in motion:
        correction = _edge_correction(ids,vertices,shape,d,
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
                residual_rms_m=rms, residual_rms_waves=rms/wavelength_m, **extra)
