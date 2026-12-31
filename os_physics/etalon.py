"""Coherent plane-parallel lossy layers for separated vector apertures."""
import numpy as np

from . import aperture_waves


def solve(packet, layers, *, source, impedance_ohm=None, forward_m=0.):
    """Use exp(-i omega t), n+i k, same lossless medium on either side."""
    return _solve(packet,layers,source=source,impedance_ohm=impedance_ohm,forward_m=forward_m)


def _solve(packet, layers, *, source, impedance_ohm=None, forward_m=0.,
           rear_m=None, nominal_m=None, cavity=None, lateral=None, meter=None):
    waves = aperture_waves.solve(packet, impedance_ohm=impedance_ohm,forward_m=forward_m)
    beam = waves["forward"]
    plane = beam["plane"]
    e = np.asarray([plane["ex"],plane["ey"]])
    e = e[...,0]+1j*e[...,1]
    if not isinstance(source,str) or not source.strip() or not layers:
        raise ValueError("give source and one or more layers")
    n0 = plane["n"]
    k0 = 2*np.pi/(plane["wavelength_nm"]*1e-9)
    weight = plane["dx_nm"]*plane["dy_nm"]*1e-18/(2*waves["impedance_ohm"])
    incident = weight*(abs(e)**2).sum(axis=0)

    index,thickness,phase = [n0],[],[]
    for row in layers:
        if set(row)-{"k"} != {"n","thickness_m"}:
            raise ValueError("give n, thickness_m and optional k")
        if rear_m is None:
            if (any(type(v) not in (int,float) or not np.isfinite(v) for v in row.values())
                    or min(row["n"],row["thickness_m"]) <= 0 or row.get("k",0)<0):
                raise ValueError("require positive n, thickness_m and nonnegative extinction k")
            index.append(complex(row["n"], row.get("k",0)))
            thickness.append(row["thickness_m"])
        else:
            n,k,d = (np.asarray(row[key]) for key in ("n","k","thickness_m"))
            if (any(v.shape!=incident.shape or not np.isfinite(v).all() for v in (n,k,d))
                    or np.any(n<=0) or np.any(k<0) or np.any(d<=0)):
                raise ValueError("invalid local index, extinction or thickness")
            index.append(n+1j*k)
            thickness.append(d)
        phase.append(np.exp(1j*k0*index[-1]*thickness[-1]))
    index.append(n0)

    def pair(x):
        return np.stack((np.real(x),np.imag(x)),axis=-1).tolist()

    def emit(reverse,field):
        x,y = beam["origin_nm"]
        z = beam["output_z_nm"]
        if reverse:
            ex,ey = field[:,::-1]
            ey = -ey
            y = -y-(e.shape[1]-1)*plane["dy_nm"]
            z = -z
        else:
            ex,ey = field
            z += (sum(thickness) if rear_m is None else nominal_m)*1e9
        return dict(source=source,origin_nm=[x,y],input_z_nm=z,
                    plane=dict(plane,ex=pair(ex),ey=pair(ey)))

    if lateral is not None:
        from ._lateral import solve as propagate
        response = propagate(e,plane,weight,index,thickness,k0,rear_m-(sum(thickness)-nominal_m),
                             rear_m,cavity,meter=meter,**lateral)
        for key in ("reflected","transmitted"):
            values = np.asarray(response[key+"_xy_V_m"])
            response[key] = dict(request=emit(key=="reflected",values[...,0]+1j*values[...,1]))
        return dict(source=source,waves=waves,**response)

    # Effective reflection at each right face, including everything beyond.
    # Propagators only decay, even for an opaque slab.
    load = (index[-2]-n0)/(index[-2]+n0)
    factors = []
    for i in reversed(range(len(layers))):
        r = (index[i]-index[i+1])/(index[i]+index[i+1])
        back = load*phase[i]**2
        den = 1+r*back
        factors.append(((1+r)/den, load))
        load = (r+back)/den

    extra = {}
    if cavity is not None:
        from ._etalon_backing import circulate
        front = rear_m-(sum(thickness)-nominal_m)
        e,ledger = circulate(e, load*np.exp(2j*k0*n0*front), plane, weight, meter=meter, **cavity)
        incident = weight*(abs(e)**2).sum(axis=0)
        extra["cavity"] = ledger
    rows = []
    f = 1.
    for i,(gain,right) in enumerate(reversed(factors)):
        f *= gain
        b = f*phase[i]*right   # backward wave referenced at the right face
        d = thickness[i]
        n = index[i+1]
        # Integrate |f exp(i k z) + b exp(i k (d-z))|² analytically.
        alpha = 2*k0*n.imag
        if rear_m is None:
            uniform = -np.expm1(-alpha*d)/alpha if alpha else d
        else:
            uniform = np.divide(-np.expm1(-alpha*d),alpha,out=d.copy(),where=alpha!=0)
        cross = 2*(f*b.conjugate()).real*d*np.sinc(k0*n.real*d/np.pi)*abs(phase[i])
        fraction = alpha*n.real/n0*(uniform*(abs(f)**2+abs(b)**2)+cross)
        heat = fraction*incident
        rows.append(dict(forward_left=pair(f), reverse_right=pair(b), phase_rad=np.asarray(k0*n.real*d).tolist(),
                         absorbed_W=float(heat.sum()), pixel_W=heat.tolist()))
        f *= phase[i]
    transmitted = f*2*index[-2]/(index[-2]+n0)
    total = float(incident.sum())
    if rear_m is None:
        out = total*abs(transmitted)**2
        reflected = total*abs(load)**2
    else:
        # Reference both fields to the undeformed external planes.
        front_m = rear_m-(sum(thickness)-nominal_m)
        load *= np.exp(2j*k0*n0*front_m)
        transmitted *= np.exp(1j*k0*n0*(front_m-rear_m))
        out = float((incident*abs(transmitted)**2).sum())
        reflected = float((incident*abs(load)**2).sum())
    absorbed = sum(row["absorbed_W"] for row in rows)
    if not np.isfinite([out,reflected,absorbed]).all():
        raise ValueError("nonfinite layer response")

    if cavity is not None:
        ledger["imbalance_W"] = ledger["incident_W"]-ledger["reflected_W"]-out-absorbed-ledger.get("removed_W",0.)
    return dict(**extra,source=source,waves=waves,incident_W=total,reflected_W=reflected,
                transmitted_W=out,absorbed_W=absorbed,imbalance_W=total-out-reflected-absorbed,
                reflection=pair(load),transmission=pair(transmitted),layers=rows,
                reflected=dict(request=emit(True,load*e)),transmitted=dict(request=emit(False,transmitted*e)))
