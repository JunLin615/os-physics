"""Opening energy and branch-local Newton correction for partition contact."""
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

from .overlap import TRIANGLE_RULE
from ._partition_friction import local


def opening(skins,search,samples,state,areas,dt):
    """Destroy released springs and thermalize their last stored energy once."""
    lookup = {tuple(k):a for k,a in state["anchors"]}
    ledger = []
    for s in samples:
        a,i,q = s["source"],s["face"],s["quadrature"]
        old = lookup.get((a,i,q))
        if not old or not old["active"]:
            continue
        b,j = old["target"],old["face"]
        if (s.get("pressure_Pa",0.)>0 and s["target"]==b and
                skins[b]["material"][j]==skins[b]["material"][s["target_face"]]):
            continue
        del lookup[a,i,q]
        law = search[a][b]["friction"]
        elastic = np.asarray(old["elastic_m"])
        fraction = s.get("fraction",s.get("area_fraction",1.)/3)
        energy = float(.5*areas[a][i]*fraction*law["kt_Pa_m"]*(elastic @ elastic))
        if not energy:
            continue
        # Share at the old anchor, even if the nearest partner has changed.
        point = dict(s,target=b,target_face=j,target_shape=old["shape"])
        if "table" in law:
            law = local(point,skins,law)
        source = energy*law["heat_to_source"]
        w = np.asarray(s.get("source_shape",TRIANGLE_RULE[q%3]))
        skins[a]["power"][skins[a]["rows"][i]] += source/dt*w
        skins[b]["power"][skins[b]["rows"][j]] += (energy-source)/dt*np.array(old["shape"])
        item = dict(source=a,face=i,quadrature=q,target=b,target_face=j,
                    released_J=energy,source_J=source,target_J=energy-source)
        if "table" in law:
            item.update(interface_K=point["interface_K"],share_per_K=point["share_per_K"])
        ledger.append(item)
    return dict(state,anchors=[[list(k),v] for k,v in lookup.items()]),ledger


def branch(contact):
    sites = [(s["source"],s["face"],s["quadrature"],s["target"],s.get("target_face"),
             s.get("gap_m",np.inf)<=0,s.get("transport"),s.get("sliding"),
             s.get("mu_per_K"),s.get("share_per_K")) for s in contact["samples"]]
    openings = [(r["source"],r["face"],r["quadrature"],r.get("share_per_K"))
                for r in contact.get("openings",[])]
    return sites,openings


def matrix(K,H,A,law,records,strains,alpha,trace,dt,U,T,rows,ids,evaluate,contact,settings):
    """Derivative of [mechanical residual N, thermal residual W] w.r.t. [m,K]."""
    base = sparse.bmat([[K,-H],[None,A]],format="csr")
    rr,cc,vv = [],[],[]
    if law:
        # Maxwell loss is quadratic in elastic trial strain. Scatter
        # minus its gradient to the four incident thermal traces.
        for i,(dofs,B,D,_,V) in enumerate(records):
            if not law.beta[i]:
                continue
            r = law.r[i]
            gradient = (2*V*law.beta[i]*r*(1-r)/law.scale[i])*(D @ (strains[i]-law.z[i]))
            local = np.r_[gradient @ B,np.repeat(-gradient @ alpha[i]/4,4)]
            rr.extend(np.repeat(U.size+trace[i],16))
            cc.extend(np.tile(np.r_[dofs,U.size+trace[i]],4))
            vv.extend(np.tile(-local/(4*dt),4))
    thermal = np.unique(np.concatenate([p.ravel() for p in rows.values()]))
    dofs = (3*np.unique(ids[thermal])[:,None]+np.arange(3)).ravel()
    signature = branch(contact)
    for j in np.r_[dofs,U.size+thermal]:
        h = settings["step_m" if j<U.size else "step_K"]
        def sample(sign):
            u,t = U.copy(order="C"),T.copy()
            values = u.ravel() if j<U.size else t
            k = j if j<U.size else j-U.size
            original = values[k]
            values[k] += sign*h
            if values[k]==original:
                raise ValueError("unresolved joint increment")
            _,_,c,_,power,force = evaluate(u,t)
            if branch(c)!=signature:
                raise ValueError("joint perturbation changed contact branch")
            return np.r_[force,power],values[k]
        plus,hi = sample(1.)
        minus,lo = sample(-1.)
        column = (minus-plus)/(hi-lo)
        index = np.flatnonzero(column)
        rr.extend(index)
        cc.extend([j]*len(index))
        vv.extend(column[index])
    return base+sparse.csr_matrix((vv,(rr,cc)),shape=base.shape)


def correct(J,R,Q,free):
    # Full rows are retained for support reactions, but constrained
    # increments vanish. The coupled operator need not be symmetric.
    active = np.r_[free,len(R)+np.arange(len(Q))]
    block = J[active][:,active].tocsc()
    try:
        lu = splu(block)
    except RuntimeError as exc:
        raise ValueError("singular coupled contact Jacobian") from exc
    change = np.zeros(J.shape[0])
    change[active] = lu.solve(-np.r_[R,Q][active])
    if not np.isfinite(change).all():
        raise ValueError("unresolved joint correction")
    return change[:len(R)],change[len(R):]


def pack(J,n):
    return dict(mechanical_dofs=n,shape=list(J.shape),indptr=J.indptr.tolist(),
                indices=J.indices.tolist(),data=J.data.tolist())
