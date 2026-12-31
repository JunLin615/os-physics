"""Thermoelastic trace and periodic, scalar external feedback for hot_etalon."""
from collections import Counter
from itertools import combinations

import numpy as np

from . import solid


def trace(optics, structure, triangles, thermal_nodes, translation_m):
    """Map pixel centres to a planar exterior of the undeformed backing once."""
    packet = optics["packet"]
    plane = packet["plane"]
    ny,nx = np.shape(plane["ex"])[:2]
    x,faces,ids = map(np.asarray,(structure["nodes_m"],triangles,thermal_nodes))
    shift = np.asarray(translation_m,float)
    if (shift.shape != (3,) or not np.isfinite(shift).all() or
            ids.shape != (len(x),) or ids.dtype.kind not in "iu" or ids.min()<0 or
            faces.ndim != 2 or faces.shape[1] != 3 or faces.dtype.kind not in "iu" or
            not len(faces) or faces.min()<0 or faces.max()>=len(x)):
        raise ValueError("give backing triangles, thermal node indices and xyz translation")
    exterior = Counter(tuple(sorted(f)) for c in structure["tetrahedra"] for f in combinations(c,3))
    if any(exterior[tuple(sorted(f))] != 1 for f in faces):
        raise ValueError("use exterior backing faces")
    z = (packet["output_z_nm"]*1e-9+optics.get("forward_m",0.)+shift[2]
         + sum(a["thickness_m"] for a in optics["layers"]))
    if not np.allclose(x[faces,2],z,rtol=0,atol=1e-12):
        raise ValueError("align the undeformed rear plane to the backing")
    xy = x[faces,:2]
    inverse = np.linalg.inv(xy[:,1:]-xy[:,:1])
    mapping = []
    missing = []
    for j,i in np.ndindex(ny,nx):
        p = (np.asarray(packet["origin_nm"])+[i*plane["dx_nm"],j*plane["dy_nm"]])*1e-9+shift[:2]
        b = np.einsum("ij,ijk->ik",p-xy[:,0],inverse)
        weights = np.column_stack((1-b.sum(axis=1),b))
        hits = np.flatnonzero(weights.min(axis=1)>=-1e-12)
        if not len(hits):
            missing.append([j,i])
        else:
            if (weights[hits].min(axis=1)>1e-12).sum()>1:
                raise ValueError("overlapping backing faces")
            k = hits[0]
            mapping.append((faces[k],weights[k]))
    if missing:
        raise ValueError(f"unmapped backing pixels yx {missing}")

    def evaluate(delta):
        if ids.max()>=len(delta):
            raise ValueError("unknown backing temperature node")
        result = solid.solve(**structure,delta_K=delta[ids].tolist())
        u = np.asarray(result["displacement_m"])[:,2]
        edges = {tuple(edge):d[2] for edge,d in zip(result.get("mid_edges",[]),
                                                    result.get("mid_displacement_m",[]))}
        rear = []
        for face,w in mapping:
            value = w @ u[face]
            if edges:
                value = (w*(2*w-1)) @ u[face] + sum(
                    4*w[a]*w[b]*edges[tuple(sorted((face[a],face[b])))]
                    for a,b in combinations(range(3),2))
            rear.append(value)
        return np.reshape(rear,(ny,nx)),result

    return evaluate,dict(frame=structure["frame"],translation_m=translation_m,
                         mapped=nx*ny,unmapped_yx=[],rear_z_m=z)


def circulate(e, reflection, plane, weight, *, distance_m, amplitude, tolerance, max_rounds):
    """Lossless entrance coupler [-r,t;t,r], periodic propagation in lab xy axes."""
    if (type(max_rounds) is not int or max_rounds<1 or
            not 0<distance_m<np.inf or not -1<amplitude<1 or not 0<tolerance<1):
        raise ValueError("check cavity spacing, amplitude, tolerance and round limit")
    ny,nx = reflection.shape
    wavelength = plane["wavelength_nm"]/plane["n"]
    fx,fy = np.meshgrid(np.fft.fftfreq(nx,plane["dx_nm"]),np.fft.fftfreq(ny,plane["dy_nm"]))
    radial = wavelength*np.hypot(fx,fy)
    if np.any(radial>=1):
        raise ValueError("external cavity needs propagating periodic bins")
    phase = np.exp(2j*np.pi*(distance_m*1e9/wavelength)*np.sqrt(1-radial**2))

    def propagate(field):
        return np.fft.ifft2(np.fft.fft2(field)*phase)

    t = np.sqrt(1-amplitude**2)
    launched = t*propagate(e)
    current = launched
    scale = np.linalg.norm(launched)
    for n in range(1,max_rounds+1):
        back = propagate(reflection*current)
        updated = launched+amplitude*propagate(back)
        mismatch = np.linalg.norm(updated-current)/scale if scale else 0.
        if mismatch<=tolerance:
            escaped = t*back-amplitude*e
            return current,dict(rounds=n,relative_residual=float(mismatch),
                                incident_W=float(weight*np.sum(abs(e)**2)),
                                reflected_W=float(weight*np.sum(abs(escaped)**2)),
                                reflected_xy_V_m=np.stack((escaped.real,escaped.imag),axis=-1).tolist())
        current = updated
    raise ValueError(f"unresolved external cavity after {n} rounds, mismatch {mismatch}")
