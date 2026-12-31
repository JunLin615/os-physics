"""Thermoelastic trace and scalar external feedback for hot_etalon."""
from collections import Counter
from itertools import combinations

import numpy as np

from . import solid


def trace(optics, structure, triangles, thermal_nodes, translation_m, membrane=None):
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

    if len(set(tuple(sorted(face)) for face in faces))!=len(faces):
        raise ValueError("duplicate backing face")

    def evaluate(delta):
        if ids.max()>=len(delta):
            raise ValueError("unknown backing temperature node")
        model = structure
        if membrane is not None:
            model,ledger = _membrane(structure,x,faces,delta[ids],**membrane)
        result = solid.solve(**model,delta_K=delta[ids].tolist())
        if membrane is not None:
            result["membrane"] = ledger
            if membrane.get("elastic") is not None:
                from ._film_trace import film_fields
                fields = film_fields(x,faces,mapping,result,delta[ids],**membrane)
                face,centre,low,high = zip(*fields)
                ledger.update(face_yx=np.reshape(face,(ny,nx)).tolist(),
                              centre_strain_xy=np.reshape(centre,(ny,nx,3)).tolist(),
                              low_stress_Pa=np.reshape(low,(ny,nx,3)).tolist(),
                              high_stress_Pa=np.reshape(high,(ny,nx,3)).tolist())
            if membrane.get("slope_penalty") is not None:
                from ._film_trace import seam_report
                ledger["seams"] = seam_report(x,faces,result)
        from ._film_trace import readings
        result["strain_xy"] = np.reshape(list(readings(x,mapping,result)),(ny,nx,3)).tolist()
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


def _membrane(structure,x,faces,temperature,*,thickness_m,stress_Pa,slope_Pa_K=(0.,0.,0.),elastic=None,offset_m=None,slope_penalty=None):
    """Negative virtual work of a prescribed thin film on a planar P1/P2 trace."""
    thickness = np.broadcast_to(np.asarray(thickness_m,float),(len(faces),))
    stress,slope = (np.broadcast_to(np.asarray(a,float),(len(faces),3)) for a in
                    (stress_Pa,slope_Pa_K))
    if (not np.isfinite(thickness).all() or np.any(thickness<=0) or
            not np.isfinite(stress).all() or not np.isfinite(slope).all()):
        raise ValueError("give finite membrane data with positive thickness")
    quadratic = structure.get("order",1)==2
    if offset_m is not None and (not quadratic or not np.isfinite(float(offset_m))):
        raise ValueError("eccentric film needs a P2 solid and finite signed offset")
    loads = np.zeros_like(x,dtype=float)
    mid = {}
    for face,h,s,k in zip(faces,thickness,stress,slope):
        spans = x[face[1:],:2]-x[face[0],:2]
        area = abs(np.linalg.det(spans))/2
        grad = np.array([[-1,-1],[1,0],[0,1]]) @ np.linalg.inv(spans).T
        # Exact for affine stress times affine basis derivatives.
        for w in np.eye(3)*.5+1/6:
            xx,yy,xy = s+k*(w @ temperature[face])
            force = -h*area/3 * grad @ np.array([[xx,xy],[xy,yy]])
            loads[face,:2] += (4*w[:,None]-1)*force if quadratic else force
            if quadratic:
                for a,b in combinations(range(3),2):
                    pair = tuple(sorted((int(face[a]),int(face[b]))))
                    mid.setdefault(pair,np.zeros(3))[:2] += 4*(w[a]*force[b]+w[b]*force[a])
        if offset_m is not None:
            from ._film_trace import curvature
            stress_mean = s+k*temperature[face].mean()
            bend = -area*h*offset_m*(curvature(grad).T @ stress_mean)
            loads[face,2] += bend[:3]
            for edge,value in zip(combinations(face,2),bend[3:]):
                mid[tuple(sorted(edge))][2] += value
    if slope_penalty is not None:
        if offset_m is None or elastic is None:
            raise ValueError("slope penalty needs elastic film and signed offset")
        from ._film_trace import seam_loads
        seam_loads(x,faces,mid,loads,thickness,offset_m,stress,slope,temperature)
    total = loads.sum(axis=0)
    moment = np.cross(x,loads).sum(axis=0)
    for (a,b),value in mid.items():
        total += value
        moment += np.cross((x[a]+x[b])/2,value)
    extra = [[list(pair),f.tolist()] for pair,f in mid.items()]
    existing = structure.get("loads_N")
    if existing is not None and np.shape(existing)!=loads.shape:
        raise ValueError("one xyz force per backing vertex")
    model = dict(structure,loads_N=(loads if existing is None else loads+existing).tolist(),
                 midpoint_loads_N=list(structure.get("midpoint_loads_N",()))+extra)
    if elastic is not None:
        if "surface_membrane" in structure or set(elastic)!={"E_Pa","nu","source"}:
            raise ValueError("give one elastic film with E_Pa, nu and source")
        model["surface_membrane"] = dict(triangles=faces.tolist(),thickness_m=thickness_m,offset_m=offset_m,**elastic)
        if slope_penalty is not None:
            model["surface_membrane"]["slope_penalty"] = slope_penalty
    return model,dict(force_N=total.tolist(),moment_Nm=moment.tolist(),
                      loads_N=loads.tolist(),midpoint_loads_N=extra)


def _finite_leg(plane,distance_m,shape,*,padding,stack_mask=None,entrance_mask=None,shift_m=None):
    """Band-limited angular spectrum, zero extension and a finite receiving stop."""
    if type(padding)!=int or padding<2:
        raise ValueError("finite propagation needs integer padding >= 2")
    ny,nx = shape
    sy,sx = ny*padding,nx*padding
    wavelength = plane["wavelength_nm"]*1e-9/plane["n"]
    dx,dy = (plane[k]*1e-9 for k in ("dx_nm","dy_nm"))
    fx,fy = np.meshgrid(np.fft.fftfreq(sx,dx),np.fft.fftfreq(sy,dy))
    q = 1-(wavelength*fx)**2-(wavelength*fy)**2
    band = ((q>0) & (abs(wavelength*fx)<=1/np.hypot(1,2*distance_m/(sx*dx)))
            & (abs(wavelength*fy)<=1/np.hypot(1,2*distance_m/(sy*dy))))
    transfer = np.zeros_like(q,dtype=complex)
    transfer[band] = np.exp(2j*np.pi*distance_m/wavelength*np.sqrt(q[band]))
    if shift_m is not None:
        transfer = transfer*np.exp(-2j*np.pi*(fx*shift_m[...,0,None,None]+fy*shift_m[...,1,None,None]))
    masks = [np.ones(shape) if m is None else np.asarray(m,float)
             for m in (stack_mask,entrance_mask)]
    if any(m.shape!=shape or not np.isfinite(m).all() or np.any((m<0)|(m>1)) for m in masks):
        raise ValueError("use real amplitude masks in [0,1] on the input grid")

    def propagate(field,reverse=False,loss=None):
        # Identical offsets at both ends allow padding entirely on the high side.
        full = np.fft.ifft2(np.fft.fft2(field,s=(sy,sx),axes=(-2,-1))*transfer)
        cropped = full[...,:ny,:nx]
        result = cropped*masks[int(reverse)]
        if loss is not None:
            def power(a):
                return float(np.sum(abs(a)**2))
            whole,window = power(full),power(cropped)
            loss.update(filtered=power(field)-whole,outside=whole-window,stop=window-power(result))
        return result
    return propagate,int(band.sum())


def circulate(e, reflection, plane, weight, *, distance_m, amplitude, tolerance, max_rounds, finite=None, meter=None):
    """Lossless entrance coupler [-r,t;t,r], propagation in lab xy axes."""
    if (type(max_rounds) is not int or max_rounds<1 or
            not 0<distance_m<np.inf or not -1<amplitude<1 or not 0<tolerance<1):
        raise ValueError("check cavity spacing, amplitude, tolerance and round limit")
    ledger = {}
    if finite is None:
        ny,nx = e.shape[1:]
        wavelength = plane["wavelength_nm"]/plane["n"]
        fx,fy = np.meshgrid(np.fft.fftfreq(nx,plane["dx_nm"]),np.fft.fftfreq(ny,plane["dy_nm"]))
        radial = wavelength*np.hypot(fx,fy)
        if np.any(radial>=1):
            raise ValueError("external cavity needs propagating periodic bins")
        phase = np.exp(2j*np.pi*(distance_m*1e9/wavelength)*np.sqrt(1-radial**2))

        def propagate(field,reverse=False):
            return np.fft.ifft2(np.fft.fft2(field)*phase)
    else:
        propagate,bins = _finite_leg(plane,distance_m,e.shape[1:],**finite)
        ledger.update(propagating_bins=bins,padding=finite["padding"])

    t = np.sqrt(1-amplitude**2)
    launched = t*propagate(e)
    current = launched
    scale = np.linalg.norm(launched)
    from ._wave_budget import Pause, pack, unpack
    first = 1
    if meter is not None and "cavity" in meter.state:
        first,field = meter.state.pop("cavity")
        current = unpack(field)
    for n in range(first,max_rounds+1):
        try:
            if meter is not None and not callable(reflection):
                meter.take()
            reflected = reflection(current) if callable(reflection) else reflection*current
        except Pause as pause:
            pause.state["cavity"] = [n,pack(current)]
            raise
        back = propagate(reflected,reverse=True)
        updated = launched+amplitude*propagate(back)
        mismatch = np.linalg.norm(updated-current)/scale if scale else 0.
        if mismatch<=tolerance:
            escaped = t*back-amplitude*e
            if finite is not None:
                # Account once on the converged coherent fields, never sum iterates.
                removed = 0.
                for name,field,reverse in (("forward",t*e+amplitude*back,False),
                                            ("return",reflected,True)):
                    loss = {}
                    propagate(field,reverse,loss)
                    for k,v in loss.items():
                        ledger[name+"_"+k+"_W"] = weight*v
                        removed += weight*v
                ledger["removed_W"] = removed
            return current,dict(**ledger,rounds=n,relative_residual=float(mismatch),
                                incident_W=float(weight*np.sum(abs(e)**2)),
                                reflected_W=float(weight*np.sum(abs(escaped)**2)),
                                reflected_xy_V_m=np.stack((escaped.real,escaped.imag),axis=-1).tolist())
        current = updated
    raise ValueError(f"unresolved external cavity after {n} rounds, mismatch {mismatch}")
