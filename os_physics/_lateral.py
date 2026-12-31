"""Bidirectional split-step propagation with passive, power-normalized ports."""
import numpy as np

from ._etalon_backing import _finite_leg, circulate


def _pair(x):
    return np.stack((x.real,x.imag),axis=-1).tolist()


def solve(e,plane,weight,index,thickness,k0,front,rear,cavity,*,padding,tolerance,max_rounds,
          reference_n,reference_m):
    shape = e.shape[1:]
    count = len(thickness)
    if (type(max_rounds)!=int or max_rounds<1 or not 0<tolerance<1 or
            np.shape(reference_n)!=(count,) or np.shape(reference_m)!=(count,) or
            not np.isfinite([reference_n,reference_m]).all() or min(reference_n)<=0 or
            min(reference_m)<=0):
        raise ValueError("check lateral reference media, tolerance and iteration limit")
    n0 = plane["n"]
    phase = np.exp(1j*k0*n0*front)
    ports = np.array([n0,*reference_n,n0],float)
    r = (ports[:-1]-ports[1:])/(ports[:-1]+ports[1:])
    t = np.sqrt(1-r*r)
    operators = []
    for n,d,m,h in zip(index[1:-1],thickness,reference_n,reference_m):
        # Exact complex slab between two identical lossless reference media.
        rho = (m-n)/(m+n)
        p = np.exp(1j*k0*n*d)
        den = 1-(rho*p)**2
        reflect = rho*(1-p*p)/den
        transmit = (1-rho*rho)*p/den
        leg,bins = _finite_leg(dict(plane,n=m),h/2,shape,padding=padding)
        operators.append((reflect,transmit,leg,np.exp(-.5j*k0*m*h),bins))

    def power(x):
        return weight*(abs(x)**2).sum(axis=0)

    def scatter(incident):
        scale = np.linalg.norm(incident)
        left = [np.zeros_like(e) for _ in operators]
        right = [np.zeros_like(e) for _ in operators]
        left[0] = t[0]*phase*incident
        for iteration in range(1,max_rounds+1):
            rows = []
            back,forward = [],[]
            for a,b,(R,T,leg,carrier,bins) in zip(left,right,operators):
                u,v = carrier*leg(a),carrier*leg(b)
                x,y = R*u+T*v,T*u+R*v
                back.append(carrier*leg(x))
                forward.append(carrier*leg(y))
                heat = power(u)+power(v)-power(x)-power(y)
                removed = (power(a)+power(b)-power(u)-power(v)+power(x)+power(y)
                           -power(back[-1])-power(forward[-1]))
                rows.append(dict(pixel_W=heat,absorbed_W=float(heat.sum()),
                                 removed_W=float(removed.sum()),propagating_bins=bins))
            new_left = [t[0]*phase*incident-r[0]*back[0]]
            new_right = []
            for i in range(1,count):
                new_left.append(t[i]*forward[i-1]-r[i]*back[i])
                new_right.append(r[i]*forward[i-1]+t[i]*back[i])
            new_right.append(r[-1]*forward[-1])
            error = np.linalg.norm(np.subtract(new_left+new_right,left+right))
            mismatch = float(error/scale) if scale else 0.
            if mismatch<=tolerance:
                reflected = phase*(r[0]*phase*incident+t[0]*back[0])
                transmitted = np.exp(-1j*k0*n0*rear)*t[-1]*forward[-1]
                return reflected,transmitted,rows,iteration,mismatch
            left,right = new_left,new_right
        raise ValueError(f"unresolved layer propagation after {iteration} rounds, mismatch {mismatch}")

    extra = {}
    if cavity is not None:
        e,ledger = circulate(e,lambda field:scatter(field)[0],plane,weight,**cavity)
        extra["cavity"] = ledger
    reflected,transmitted,rows,iteration,mismatch = scatter(e)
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
