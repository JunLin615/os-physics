"""Local temperature feedback for thermally split follower skins."""
import numpy as np
from scipy import sparse

from .overlap import TRIANGLE_RULE


def install(search, tables):
    """Attach private laws to the current search, keeping restart pairs unchanged."""
    for source,targets in tables.items():
        for target,rows in targets.items():
            pair = search.get(source,{}).get(target,{})
            values = np.asarray(rows,float)
            if ("friction" not in pair or values.ndim!=2 or values.shape[1]!=3 or len(values)<2
                    or not np.isfinite(values).all() or values[0,0]<=0 or np.any(np.diff(values[:,0])<=0)
                    or np.any(values[:,1:]<0) or np.any(values[:,1]>pair["friction"]["mu"])
                    or np.any(values[:,2]>1)):
                raise ValueError("give ordered K, bounded mu and source share for a friction pair")
            search[source][target] = dict(pair,friction=dict(pair["friction"],table=values))


def _shapes(s,skins):
    a,b = skins[s["source"]],skins[s["target"]]
    return (a["rows"][s["face"]],b["rows"][s["target_face"]],
            np.asarray(s.get("source_shape",TRIANGLE_RULE[s["quadrature"]%3])),
            np.asarray(s["target_shape"]))


def local(s,skins,law):
    left,right,w,v = _shapes(s,skins)
    t = .5*(w@skins[s["source"]]["t"][left]+v@skins[s["target"]]["t"][right])
    table = law["table"]
    if not table[0,0]<=t<=table[-1,0]:
        raise ValueError("friction temperature outside table")
    j = max(1,np.searchsorted(table[:,0],t))
    a,b = table[j-1:j+1]
    slope = (b[1:]-a[1:])/(b[0]-a[0])
    mu,share = a[1:]+slope*(t-a[0])
    s.update(interface_K=float(t),mu=float(mu),heat_to_source=float(share),
             mu_per_K=float(slope[0]),share_per_K=float(slope[1]))
    return dict(law,mu=float(mu),heat_to_source=float(share))


def tangent(samples,skins,search,dt,n):
    """Derivative of the two heat sources at fixed geometry and incoming spring."""
    rows,cols,values = [],[],[]
    for s in samples:
        if "interface_K" not in s or not s["sliding"]:
            continue
        left,right,w,v = _shapes(s,skins)
        ids = np.r_[left,right]
        law = search[s["source"]][s["target"]]["friction"]
        p = s["pressure_Pa"]
        dwork = s["area_m2"]*p*s["mu_per_K"]*(s["slip_m"]-s["mu"]*p/law["kt_Pa_m"])
        source = s["heat_to_source"]*dwork+s["share_per_K"]*s["slip_work_J"]
        block = np.outer(np.r_[source*w,(dwork-source)*v],np.r_[w,v])/(2*dt)
        rows.extend(np.repeat(ids,6))
        cols.extend(np.tile(ids,6))
        values.extend(block.ravel())
    return sparse.csr_matrix((values,(rows,cols)),shape=(n,n))
