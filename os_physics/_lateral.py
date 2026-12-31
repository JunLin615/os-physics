"""Bidirectional split-step propagation with passive, power-normalized ports."""
import numpy as np

from ._wave_budget import Pause, unpack
from ._etalon_backing import _finite_leg, circulate


def _pair(x):
    return np.stack((x.real,x.imag),axis=-1).tolist()


def _junction(a, b):
    """Real symmetric square roots of transverse admittance, in lab axes.

    Tangential E = 2 (A²+B²)^(-1) (A left + B right). Return the
    scattering blocks in normalized waves, including polarization mixing.
    """
    inverse = 2*np.linalg.inv(a@a+b@b)
    identity = np.eye(2)
    blocks = (a@inverse@a-identity, a@inverse@b, b@inverse@a, b@inverse@b-identity)
    def scatter(left, right):
        def apply(matrix, field):
            return np.einsum("...ij,j...->i...",matrix,field)
        r,t,u,v = blocks
        return apply(r,left)+apply(t,right), apply(u,left)+apply(v,right)
    return scatter


def solve(e,plane,weight,index,thickness,k0,front,rear,cavity,*,padding,tolerance,max_rounds,
          reference_n,reference_m,slices=1,principal=None,vector_ports=False,meter=None):
    shape = e.shape[1:]
    count = len(thickness)
    if (type(max_rounds)!=int or max_rounds<1 or not 0<tolerance<1 or
            np.shape(reference_n)!=(count,) or np.shape(reference_m)!=(count,) or
            not np.isfinite([reference_n,reference_m]).all() or min(reference_n)<=0 or
            min(reference_m)<=0):
        raise ValueError("check lateral reference media, tolerance and iteration limit")
    n0 = plane["n"]
    phase = np.exp(1j*k0*n0*front)
    if type(slices)!=int or slices<1:
        raise ValueError("positive integer optical slices required")
    if principal is None:
        principal = [None]*count
    if not isinstance(principal,list) or len(principal)!=count:
        raise ValueError("one principal-axis prescription per layer")
    ports = np.array([n0,*np.repeat(reference_n,slices),n0],float)
    r = (ports[:-1]-ports[1:])/(ports[:-1]+ports[1:])
    t = np.sqrt(1-r*r)
    if type(vector_ports) is not bool:
        raise ValueError("vector_ports must be boolean")
    ambient = np.eye(2)*np.sqrt(n0)
    roots = [ambient]
    operators = []
    for n,d,m,h,law in zip(index[1:-1],thickness,reference_n,reference_m,principal):
        axes = np.eye(2)
        shift = None
        port = m
        root = np.eye(2)*np.sqrt(m)
        h = h/slices
        if law is not None:
            if (not isinstance(law,dict) or set(law)-{"axis_rad","delta_n","slope_xy","source"}
                    or not isinstance(law.get("source"),str) or not law["source"].strip()):
                raise ValueError("give sourced principal axes")
            angle, delta = [np.asarray(law[k],float) for k in ("axis_rad","delta_n")]
            if any(a.shape not in ((),shape) or not np.isfinite(a).all() for a in (angle,delta)):
                raise ValueError("give finite scalar or pixel principal data")
            slopes = np.array(law.get("slope_xy",np.zeros((2,2))),float)
            if slopes.shape!=(2,2) or not np.isfinite(slopes).all():
                raise ValueError("check principal data")
            c,s = np.cos(angle),np.sin(angle)
            axes = np.array([[c,s],[-s,c]])
            if angle.ndim and np.any(slopes):
                raise ValueError("varying axes require zero walk-off")
            if not angle.ndim:
                shift = slopes*(h/2)
            n = np.stack([n,n+delta])
            if vector_ports:
                if np.min(m+delta)<=0:
                    raise ValueError("positive principal port admittances required")
                port = np.stack([np.full(shape,m),np.broadcast_to(m+delta,shape)])
                root = np.einsum("ki...,k...,kj...->...ij",axes,np.sqrt(port),axes)
            if np.min(n.real)<=0:
                raise ValueError("positive principal indices required")
        roots.extend([root]*slices)
        rho = (port-n)/(port+n)
        p = np.exp(1j*k0*n*d/slices)
        den = 1-(rho*p)**2
        reflect = rho*(1-p*p)/den
        transmit = (1-rho*rho)*p/den
        leg,bins = _finite_leg(dict(plane,n=m),h/2,shape,padding=padding,shift_m=shift)
        reverse = leg if shift is None else _finite_leg(
            dict(plane,n=m),h/2,shape,padding=padding,shift_m=-shift)[0]
        operators.extend([(reflect,transmit,leg,reverse,np.exp(-.5j*k0*m*h),bins,axes)]*slices)

    roots.append(ambient)
    if vector_ports:
        boundaries = [_junction(a,b) for a,b in zip(roots,roots[1:])]

    def rotate(matrix,field):
        return np.einsum("ij...,j...->i...",matrix,field)

    def power(x):
        return weight*(abs(x)**2).sum(axis=0)

    def scatter(incident):
        scale = np.linalg.norm(incident)
        left = [np.zeros_like(e) for _ in operators]
        right = [np.zeros_like(e) for _ in operators]
        launch = phase*incident
        left[0] = boundaries[0](launch,right[0])[1] if vector_ports else t[0]*launch
        first = 1
        if meter is not None and "scatter" in meter.state:
            first,a,b = meter.state.pop("scatter")
            left,right = list(unpack(a)),list(unpack(b))
        for iteration in range(first,max_rounds+1):
            if meter is not None:
                try:
                    meter.take()
                except Pause as pause:
                    pause.state["scatter"] = [iteration,_pair(np.asarray(left)),_pair(np.asarray(right))]
                    raise
            rows = []
            back,forward = [],[]
            for a,b,(R,T,leg,reverse,carrier,bins,axes) in zip(left,right,operators):
                # A pixel basis belongs at the local screen. Diffract lab fields.
                def inward(field, travel):
                    if axes.ndim==2:
                        return carrier*travel(rotate(axes,field))
                    return rotate(axes,carrier*travel(field))

                def outward(field, travel):
                    basis = axes.swapaxes(0,1)
                    if axes.ndim==2:
                        return rotate(basis,carrier*travel(field))
                    return carrier*travel(rotate(basis,field))

                u,v = inward(a,leg),inward(b,reverse)
                x,y = R*u+T*v,T*u+R*v
                back.append(outward(x,reverse))
                forward.append(outward(y,leg))
                heat = power(u)+power(v)-power(x)-power(y)
                removed = (power(a)+power(b)-power(u)-power(v)+power(x)+power(y)
                           -power(back[-1])-power(forward[-1]))
                rows.append(dict(pixel_W=heat,absorbed_W=float(heat.sum()),
                                 removed_W=float(removed.sum()),propagating_bins=bins))
            if vector_ports:
                outgoing = [fn(a,b) for fn,a,b in zip(boundaries,[launch]+forward,
                                                       back+[np.zeros_like(e)])]
                new_left = [pair[1] for pair in outgoing[:-1]]
                new_right = [pair[0] for pair in outgoing[1:]]
            else:
                new_left = [t[0]*phase*incident-r[0]*back[0]]
                new_right = []
                for i in range(1,len(operators)):
                    new_left.append(t[i]*forward[i-1]-r[i]*back[i])
                    new_right.append(r[i]*forward[i-1]+t[i]*back[i])
                new_right.append(r[-1]*forward[-1])
            error = np.linalg.norm(np.subtract(new_left+new_right,left+right))
            mismatch = float(error/scale) if scale else 0.
            if mismatch<=tolerance:
                reflected = phase*(outgoing[0][0] if vector_ports else r[0]*launch+t[0]*back[0])
                transmitted = np.exp(-1j*k0*n0*rear)*(outgoing[-1][1] if vector_ports else t[-1]*forward[-1])
                return reflected,transmitted,rows,iteration,mismatch
            left,right = new_left,new_right
        raise ValueError(f"unresolved layer propagation after {iteration} rounds, mismatch {mismatch}")

    extra = {}
    if cavity is not None:
        if meter is not None and "converged" in meter.state:
            field,ledger = meter.state.pop("converged")
            e = unpack(field)
        else:
            e,ledger = circulate(e,lambda field:scatter(field)[0],plane,weight,meter=meter,**cavity)
        extra["cavity"] = ledger
    try:
        reflected,transmitted,rows,iteration,mismatch = scatter(e)
    except Pause as pause:
        if cavity is not None:
            pause.state["converged"] = [_pair(e),ledger]
        raise
    if slices>1:
        grouped = []
        for i in range(0,len(rows),slices):
            group = rows[i:i+slices]
            grouped.append(dict(pixel_W=sum(v["pixel_W"] for v in group),
                absorbed_W=sum(v["absorbed_W"] for v in group),
                removed_W=sum(v["removed_W"] for v in group),
                propagating_bins=group[0]["propagating_bins"],
                slice_absorbed_W=[v["absorbed_W"] for v in group]))
        rows = grouped
    for row in rows:
        row["pixel_W"] = row["pixel_W"].tolist()
    total,out,returned = (float(power(x).sum()) for x in (e,transmitted,reflected))
    absorbed,removed = (sum(row[key] for row in rows) for key in ("absorbed_W","removed_W"))
    if not np.isfinite([total,out,returned,absorbed,removed]).all():
        raise ValueError("nonfinite lateral response")
    if cavity is not None:
        ledger["imbalance_W"] = (ledger["incident_W"]-ledger["reflected_W"]-out-absorbed
                                 -removed-ledger.get("removed_W",0.))
    return dict(**extra,incident_W=total,transmitted_W=out,reflected_W=returned,
                absorbed_W=absorbed,removed_W=removed,imbalance_W=total-out-returned-absorbed-removed,
                layers=rows,rounds=iteration,relative_residual=mismatch,
                reflected_xy_V_m=_pair(reflected),transmitted_xy_V_m=_pair(transmitted))
