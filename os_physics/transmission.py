"""First-order transmitted path through a single planar thermal window."""
from itertools import combinations

import numpy as np

from . import solve as model


def _ray(vertices, inverse, cells, point, z0, thickness):
    """Clip a normalized vertical line to P1 tetrahedra, counting shared traces once."""
    start = np.r_[point,z0]
    local = np.einsum("kij,kj->ki",inverse,start-vertices[:,0])
    slope = thickness*inverse[:,:,2]
    a = np.column_stack((1-local.sum(axis=1),local))
    b = np.column_stack((-slope.sum(axis=1),slope))
    tol = 1e-11
    valid = np.all((abs(b)>tol) | (a >= -tol), axis=1)
    roots = np.divide(-a,b,out=np.zeros_like(a),where=abs(b)>tol)
    low = np.maximum(0,np.where(b>tol,roots,-np.inf).max(axis=1))
    high = np.minimum(1,np.where(b < -tol,roots,np.inf).min(axis=1))
    active = np.flatnonzero(valid & (high-low > tol))
    end = 0.
    segments = []
    for i in active[np.argsort(low[active])]:
        if high[i] <= end+tol:
            continue
        if low[i] > end+tol:
            raise ValueError(f"uncovered ray at {point.tolist()}, check frame or mesh scale")
        right = float(high[i])
        segments.append((cells[i], a[i]+end*b[i], a[i]+right*b[i], right-end))
        end = right
    if abs(end-1) > tol:
        raise ValueError(f"uncovered ray at {point.tolist()}, check frame or mesh scale")
    return segments


def _readout(xy, weights, ambient_index, wavelength):
    weights = np.asarray(weights,float)
    if (weights.shape != (len(xy),) or not np.isfinite(weights).all() or np.any(weights < 0)
            or not 0 < weights.sum() < np.inf):
        raise ValueError("provide nonnegative ray weights with finite positive sum")
    weights = weights/weights.sum()
    origin = xy[np.argmax(weights)]
    delta = xy-origin
    center = origin+weights @ delta
    offset = delta-weights @ delta
    root = np.sqrt(weights)
    matrix = offset*root[:,None]
    singular = np.linalg.svd(matrix, compute_uv=False)
    if len(singular) != 2 or singular[1] <= singular[0]*1e-12 or np.count_nonzero(weights) < 3:
        raise ValueError("need a noncollinear illuminated aperture")
    # Common geometry lets the two path terms share an identical plane fit.
    inverse = np.linalg.pinv(matrix)
    def fit(rows):
        path = np.array([[r["thermo_optic_m"],r["thickness_path_m"],r["path_change_m"]] for r in rows])
        piston = weights @ path
        slope = inverse @ (root[:,None]*(path-piston))
        residual = path-piston-offset @ slope
        second = residual.T @ (weights[:,None]*residual)
        result = dict(center_m=center.tolist(), condition=float(singular[0]/singular[1]),
                      cross_m2=float(second[0,1]))
        for j,key in enumerate(("thermo_optic","thickness","total")):
            rms = float(np.sqrt(second[j,j]))
            result[key] = dict(piston_m=float(piston[j]), path_gradient=slope[:,j].tolist(),
                               angle_rad=(slope[:,j]/ambient_index).tolist(),
                               residual_m=residual[:,j].tolist(), rms_m=rms, rms_waves=rms/wavelength)
        return result
    return fit


def solve(case, frame, xy_m, index, dn_per_K, range_K, wavelength_m, source, ambient_index=1.,
          weights=None):
    """Evaluate +z rays between fixed exterior reference planes at each saved state."""
    if (case.get("kind") != "parts" or len(case["parts"]) != 1 or not case.get("thermal")
            or frame != case["frame"] or not isinstance(source,str) or not source.strip()):
        raise ValueError("use a single thermal part in the specified frame and give index source")
    xy = np.asarray(xy_m,float)
    limits = np.asarray(range_K,float)
    ref = case["thermal"]["reference_K"]
    if (xy.ndim != 2 or xy.shape[1] != 2 or not len(xy) or not np.isfinite(xy).all()
            or limits.shape != (2,) or not np.isfinite(limits).all()
            or not 0 < limits[0] <= ref <= limits[1] or limits[0] >= limits[1]
            or not np.isfinite([index,dn_per_K,wavelength_m,ambient_index]).all()
            or min(index,wavelength_m,ambient_index) <= 0
            or min(index+dn_per_K*(limits-ref)) <= 0):
        raise ValueError("check xy_m, wavelength_m and positive refractive indices over range_K")
    part = next(iter(case["parts"].values()))
    origin, size = np.array(part["origin_m"]), np.array(part["size_m"])
    if np.any(xy < origin[:2]) or np.any(xy > (origin+size)[:2]):
        raise ValueError("xy_m outside window")
    fit = None if weights is None else _readout(xy, weights, ambient_index, wavelength_m)
    out = model(case)
    mesh, fields = out["case"]["structure"], out["fields"]
    cells = np.asarray(mesh["tetrahedra"])
    vertices = np.asarray(mesh["nodes_m"])[cells]
    inverse = np.linalg.inv((vertices[:,1:]-vertices[:,:1]).transpose(0,2,1))
    rays = [_ray(vertices,inverse,cells,point,origin[2],size[2]) for point in xy]

    def evaluate(temp, motion):
        t = np.asarray(temp)
        if t.min() < limits[0] or t.max() > limits[1]:
            raise ValueError("window temperatures outside optical range_K")
        dz = np.array(motion["displacement_m"])[:,2]
        mids = {tuple(edge):v[2] for edge,v in
                zip(motion.get("mid_edges",[]),motion.get("mid_displacement_m",[]))}

        def height(ids, w):
            value = w @ dz[ids]
            if mids:
                for i,j in combinations(range(4),2):
                    a,b = sorted((ids[i],ids[j]))
                    value += 4*w[i]*w[j]*(mids[a,b]-.5*(dz[a]+dz[b]))
            return float(value)

        samples = []
        for ray in rays:
            mean = sum(length*(.5*(a+b) @ (t[ids]-ref)) for ids,a,b,length in ray)
            entrance = height(ray[0][0],ray[0][1])
            exit_z = height(ray[-1][0],ray[-1][2])
            bulk = float(size[2]*dn_per_K*mean)
            shape = (index-ambient_index)*(exit_z-entrance)
            samples.append(dict(mean_delta_K=float(mean), entrance_m=entrance, exit_m=exit_z,
                                thermo_optic_m=bulk, thickness_path_m=shape,
                                path_change_m=bulk+shape, waves=(bulk+shape)/wavelength_m))
        return samples

    result = dict(frame=frame, source=source, xy_m=xy.tolist(), thickness_m=float(size[2]),
                  reference_K=ref, wavelength_m=wavelength_m, segments=[len(r) for r in rays],
                  samples=evaluate(fields["temperature_K"],fields["structure"]))
    if "snapshots" in fields:
        result["snapshots"] = [
            dict(index=s["index"],time_s=s["time_s"],
                 samples=evaluate(fields["history_K"][s["index"]],s["structure"]))
            for s in fields["snapshots"]]
    if fit is not None:
        for state in [result, *result.get("snapshots", [])]:
            state["readout"] = fit(state["samples"])
    return result
