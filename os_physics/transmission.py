"""First-order transmitted path through a single planar thermal window."""
from itertools import combinations

import numpy as np

from . import solve as model


def _ray(vertices, inverse, cells, point, z0, thickness, stress):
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
        if stress and low[i] < end-tol:
            raise ValueError("ambiguous stress trace, move ray off internal facet")
        if high[i] <= end+tol:
            continue
        if low[i] > end+tol:
            raise ValueError(f"uncovered ray at {point.tolist()}, check frame or mesh scale")
        right = float(high[i])
        segments.append((cells[i], a[i]+end*b[i], a[i]+right*b[i], right-end, i))
        end = right
    if abs(end-1) > tol:
        raise ValueError(f"uncovered ray at {point.tolist()}, check frame or mesh scale")
    return segments


def _pressure(spec, material, limits, index, dn, ref, inverse):
    from .solid import _quadratic_B
    if (set(spec) != {"dn_per_Pa", "range_Pa", "source"} or not isinstance(spec["source"], str)
            or not spec["source"].strip() or set(material)-{"E_Pa","nu","rho_kg_m3","alpha_per_K"}):
        raise ValueError("pressure_optic requires source, dn_per_Pa, range_Pa and constant isotropic elasticity")
    coefficient = spec["dn_per_Pa"]
    bounds = np.asarray(spec["range_Pa"], float)
    if (bounds.shape != (2,) or not np.isfinite(bounds).all() or bounds[0]>=bounds[1]
            or type(coefficient) not in (float,int) or not np.isfinite(coefficient)
            or min(index+dn*(limits-ref))+min(coefficient*bounds) <= 0):
        raise ValueError("check pressure range_Pa and positive index throughout")
    modulus = material["E_Pa"]/(3*(1-2*material["nu"]))
    alpha = material.get("alpha_per_K",0.)
    gradients = np.concatenate((-inverse.sum(axis=1,keepdims=True),inverse),axis=1)

    def average(ray, temp, displacement, mids):
        mean = 0.
        for ids,a,b,length,i in ray:
            local = displacement[ids]
            if mids:
                local = np.vstack((local, [mids[tuple(sorted(edge))] for edge in combinations(ids,2)]))
            for q in (a,b):
                if mids:
                    trace = _quadratic_B(gradients[i],q)[:3].sum(axis=0) @ local.ravel()
                else:
                    trace = np.sum(gradients[i]*local)
                pressure = modulus*(3*alpha*(q @ (temp[ids]-ref))-trace)
                if not bounds[0] <= pressure <= bounds[1]:
                    raise ValueError("ray leaves pressure_optic range_Pa")
                mean += .5*length*pressure
        return float(mean)
    return average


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
        keys = ["thermo_optic","thickness","total"]
        names = ["thermo_optic_m","thickness_path_m","path_change_m"]
        if "pressure_path_m" in rows[0]:
            keys.append("pressure")
            names.append("pressure_path_m")
        path = np.array([[r[k] for k in names] for r in rows])
        piston = weights @ path
        slope = inverse @ (root[:,None]*(path-piston))
        residual = path-piston-offset @ slope
        second = residual.T @ (weights[:,None]*residual)
        result = dict(center_m=center.tolist(), condition=float(singular[0]/singular[1]),
                      cross_m2=float(second[0,1]))
        if "pressure" in keys:
            result.update(thermo_pressure_cross_m2=float(second[0,3]),
                          thickness_pressure_cross_m2=float(second[1,3]))
        for j,key in enumerate(keys):
            rms = float(np.sqrt(second[j,j]))
            result[key] = dict(piston_m=float(piston[j]), path_gradient=slope[:,j].tolist(),
                               angle_rad=(slope[:,j]/ambient_index).tolist(),
                               residual_m=residual[:,j].tolist(), rms_m=rms, rms_waves=rms/wavelength)
        return result
    return fit


def solve(case, frame, xy_m, index, dn_per_K, range_K, wavelength_m, source, ambient_index=1.,
          weights=None, pressure_optic=None, gaussian=None):
    """Evaluate +z rays between fixed exterior reference planes at each saved state."""
    if (case.get("kind") != "parts" or len(case["parts"]) != 1 or not case.get("thermal")
            or frame != case["frame"] or not isinstance(source,str) or not source.strip()):
        raise ValueError("use a single thermal part in the specified frame and give index source")
    part = next(iter(case["parts"].values()))
    origin, size = np.array(part["origin_m"]), np.array(part["size_m"])
    if gaussian is not None:
        from . import _aperture
        if xy_m is not None or weights is not None:
            raise ValueError("use xy_m=null and omit weights with gaussian")
        xy, weights, aperture = _aperture.gaussian(origin[:2],size[:2],**gaussian)
    else:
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
    if np.any(xy < origin[:2]) or np.any(xy > (origin+size)[:2]):
        raise ValueError("xy_m outside window")
    fit = None if weights is None else _readout(xy, weights, ambient_index, wavelength_m)
    out = model(case)
    mesh, fields = out["case"]["structure"], out["fields"]
    cells = np.asarray(mesh["tetrahedra"])
    vertices = np.asarray(mesh["nodes_m"])[cells]
    inverse = np.linalg.inv((vertices[:,1:]-vertices[:,:1]).transpose(0,2,1))
    pressure = None
    if pressure_optic is not None:
        pressure = _pressure(pressure_optic,case["materials"][part["material"]],limits,
                             index,dn_per_K,ref,inverse)
    rays = [_ray(vertices,inverse,cells,point,origin[2],size[2],pressure is not None) for point in xy]

    def evaluate(temp, motion):
        t = np.asarray(temp)
        if t.min() < limits[0] or t.max() > limits[1]:
            raise ValueError("window temperatures outside optical range_K")
        displacement = np.array(motion["displacement_m"])
        dz = displacement[:,2]
        mids = {tuple(edge):v for edge,v in
                zip(motion.get("mid_edges",[]),motion.get("mid_displacement_m",[]))}

        def height(ids, w):
            value = w @ dz[ids]
            if mids:
                for i,j in combinations(range(4),2):
                    a,b = sorted((ids[i],ids[j]))
                    value += 4*w[i]*w[j]*(mids[a,b][2]-.5*(dz[a]+dz[b]))
            return float(value)

        samples = []
        for ray in rays:
            mean = sum(length*(.5*(a+b) @ (t[ids]-ref)) for ids,a,b,length,_ in ray)
            entrance = height(ray[0][0],ray[0][1])
            exit_z = height(ray[-1][0],ray[-1][2])
            bulk = float(size[2]*dn_per_K*mean)
            shape = (index-ambient_index)*(exit_z-entrance)
            extra = {}
            stress_path = 0.
            if pressure is not None:
                p = pressure(ray,t,displacement,mids)
                stress_path = float(size[2]*pressure_optic["dn_per_Pa"]*p)
                extra.update(mean_pressure_Pa=p, pressure_path_m=stress_path)
            samples.append(dict(mean_delta_K=float(mean), entrance_m=entrance, exit_m=exit_z,
                                thermo_optic_m=bulk, thickness_path_m=shape,
                                path_change_m=bulk+shape+stress_path, waves=(bulk+shape+stress_path)/wavelength_m, **extra))
        return samples

    result = dict(frame=frame, source=source, xy_m=xy.tolist(), thickness_m=float(size[2]),
                  reference_K=ref, wavelength_m=wavelength_m, segments=[len(r) for r in rays],
                  samples=evaluate(fields["temperature_K"],fields["structure"]))
    if "strain_gauges" in fields["structure"]:
        result["strain_gauges"] = fields["structure"]["strain_gauges"]
    if gaussian is not None:
        result["aperture"] = aperture
    if pressure is not None:
        result["pressure_optic"] = pressure_optic
    if "snapshots" in fields:
        result["snapshots"] = [
            dict(index=s["index"],time_s=s["time_s"],
                 samples=evaluate(fields["history_K"][s["index"]],s["structure"]))
            for s in fields["snapshots"]]
        for state, saved in zip(result["snapshots"], fields["snapshots"]):
            if "strain_gauges" in saved["structure"]:
                state["strain_gauges"] = saved["structure"]["strain_gauges"]
    if fit is not None:
        for state in [result, *result.get("snapshots", [])]:
            state["readout"] = fit(state["samples"])
    return result
