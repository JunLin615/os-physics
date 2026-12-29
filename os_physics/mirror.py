"""Normal-incidence optical path for an entire planar named mirror face."""
import numpy as np
from ._radiation import _SHAPE, _WEIGHTS
from .transfer import _edge_correction, _project
from ._aperture import gaussian as beam_grid


def evaluate(points, triangles, motion, face, wavelength_m, gaussian=None):
    return _sample(points, triangles, motion, face, wavelength_m, gaussian)[0]


def _sample(points, triangles, motion, face, wavelength_m, gaussian=None):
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
    reading = dict(area_m2=float(areas.sum()), center_m=center.tolist(), normal=normal.tolist(),
                wavelength_m=wavelength_m, piston_m=float(fit[0]),
                path_gradient=np.insert(fit[1:], axis, 0.).tolist(),
                centered_rms_m=float(np.sqrt(weights @ ((path-weights @ path)**2))),
                residual_rms_m=rms, residual_rms_waves=rms/wavelength_m, **extra)
    return reading, residual, weights


def history(points, triangles, face, snapshots, settings, exposures):
    """Keep signed spatial residuals until after temporal averaging."""
    rows, residuals = [], []
    for state in snapshots:
        reading,residual,weights = _sample(points,triangles,state["structure"],face,**settings)
        rows.append(dict(time_s=state["time_s"],index=state["index"],**reading))
        if exposures is not None:
            residuals.append(residual)
    result = dict(mirror_history=rows)
    if exposures is not None:
        if len(rows)<2 or not isinstance(exposures,list) or not exposures:
            raise ValueError("mirror exposures_s needs intervals and two or more snapshots")
        order = np.argsort([row["time_s"] for row in rows])
        times = np.array([row["time_s"] for row in rows])[order]
        values = np.array([[row["piston_m"],*row["path_gradient"],*residual]
                           for row,residual in zip(rows,residuals)])[order]
        result["mirror_exposures"] = [_average(interval,times,values,weights) for interval in exposures]
    return result


def _average(interval, times, values, weights):
    if (not isinstance(interval,list) or len(interval)!=2
            or any(type(t) not in (int,float) for t in interval)
            or not times[0] <= interval[0] < interval[1] <= times[-1]):
        raise ValueError("mirror exposures_s requires [start,end] inside the snapshot span")
    start,end = interval
    # Two Gauss points integrate the square of a piecewise linear trace.
    cuts = np.r_[start,times[(times>start)&(times<end)],end]
    width = np.diff(cuts)
    t = (cuts[:-1,None]+width[:,None]*(.5+np.array([-1,1])/np.sqrt(12))).ravel()
    w = np.repeat(width/(2*(end-start)),2)
    j = np.searchsorted(times,t,side="right").clip(1,len(times)-1)
    fraction = (t-times[j-1])/(times[j]-times[j-1])
    samples = values[j-1]+fraction[:,None]*(values[j]-values[j-1])
    mean = w @ samples
    centered = samples-mean
    gradients = centered[:,1:4]
    spread = w @ (centered**2)
    return dict(interval_s=interval,segments=len(width),mean_piston_m=float(mean[0]),
                piston_std_m=float(np.sqrt(spread[0])),mean_path_gradient=mean[1:4].tolist(),
                gradient_covariance=((gradients.T*w)@gradients).tolist(),
                mean_shape_rms_m=float(np.sqrt(weights @ mean[4:]**2)),
                shape_variation_rms_m=float(np.sqrt(weights @ spread[4:])),
                instantaneous_shape_rms_m=float(np.sqrt(weights @ (w @ (samples[:,4:]**2)))))
