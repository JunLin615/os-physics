"""Sample a moving P1 reflector and prepare a finite Photonics return aperture."""
import numpy as np


def solve(forward, nodes_m, triangles, displacement_m, *, frame, translation_m,
          reflection, source):
    """Thin phase screen at normal incidence in the undeformed projected pupil."""
    if (forward.get("method") != "periodic_angular_spectrum" or
            forward.get("direction") != "forward" or forward.get("status") != "propagated" or
            not all(isinstance(v,str) and v.strip() for v in (frame,source))):
        raise ValueError("give a separated forward plane, frame and reflector provenance")
    plane = forward["plane"]
    fields = np.asarray([plane["ex"],plane["ey"]],float)
    xyz,u,t = map(np.asarray,(nodes_m,displacement_m,triangles))
    shift = np.asarray(translation_m,float)
    origin = np.array([*forward["origin_nm"], forward["output_z_nm"]],float)
    r = np.asarray(reflection,float)
    scale = np.array([plane[k] for k in ("dx_nm","dy_nm","n","wavelength_nm")],float)
    if (fields.ndim != 4 or fields.shape[-1] != 2 or not fields.size or
            xyz.ndim != 2 or xyz.shape[1] != 3 or xyz.shape != u.shape or
            t.ndim != 2 or t.shape[1] != 3 or t.dtype.kind not in "iu" or
            not len(t) or t.min()<0 or t.max()>=len(xyz) or
            shift.shape != (3,) or origin.shape != (3,) or scale.shape != (4,) or
            r.shape != (2,) or np.linalg.norm(r)>1 or np.min(scale)<=0 or
            plane["field_unit_v_m"] != 1 or
            any(a.dtype.kind not in "iuf" or not np.isfinite(a).all()
                for a in (fields,xyz,u,shift,origin,r,scale))):
        raise ValueError("use finite SI fields, triangles, xyz displacements and passive complex r")
    dx,dy,n,wave = scale
    _,ny,nx,_ = fields.shape
    xy = xyz[t,:2].astype(float)
    try:
        inverse = np.linalg.inv(xy[:,1:]-xy[:,:1])
    except np.linalg.LinAlgError as exc:
        raise ValueError("reflector must be a single graph over xy") from exc
    height = np.zeros((ny,nx))
    mask = np.zeros_like(height,dtype=bool)
    z = xyz[:,2]+u[:,2]-(origin[2]*1e-9+shift[2])
    for j,i in np.ndindex(ny,nx):
        point = (origin[:2]+[i*dx,j*dy])*1e-9+shift[:2]
        b = np.einsum("ij,ijk->ik",point-xy[:,0],inverse)
        w = np.column_stack((1-b.sum(axis=1),b))
        inside = np.flatnonzero(w.min(axis=1)>=-1e-12)
        if len(inside):
            if (w[inside].min(axis=1)>1e-12).sum()>1:
                raise ValueError("overlapping projected facets")
            k = inside[0]
            height[j,i] = w[k] @ z[t[k]]
            mask[j,i] = True
    field = fields[...,0]+1j*fields[...,1]
    phase = 4*np.pi*n*height/(wave*1e-9)
    if not np.isfinite(phase).all():
        raise ValueError("nonfinite optical phase")
    reflected = field*mask*complex(*r)*np.exp(1j*phase)
    # Rotate pi about x for a right-handed return frame. Flip rows and Ey.
    def pairs(a):
        return np.stack((a.real,a.imag),axis=-1)[::-1].tolist()
    emit = dict(plane,ex=pairs(reflected[0]),ey=pairs(-reflected[1]))
    request = dict(source=source,plane=emit,input_z_nm=-float(origin[2]),
                   origin_nm=[float(origin[0]),float(-origin[1]-(ny-1)*dy)])
    flux = np.asarray(forward["flux_z_W_m2"],float)
    if flux.shape != mask.shape or not np.isfinite(flux).all():
        raise ValueError("require finite signed incident flux per sample")
    return dict(frame=frame,translation_m=shift.tolist(),return_axes=["x","-y","-z"],
                incident_source=forward["source"],mapped=int(mask.sum()),
                unmapped_yx=np.argwhere(~mask).tolist(),
                incident_outside_W=float(flux[~mask].sum()*dx*dy*1e-18),
                phase_rad=np.where(mask,phase,None).tolist(),request=request)
