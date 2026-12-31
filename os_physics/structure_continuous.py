"""Frozen-temperature P1 stop dynamics on a fixed or translating support."""
import argparse
import json
from pathlib import Path

import numpy as np

from . import solid_pulse, stage_continuous, project
from .stage_stack import _numbers


def assemble(*, structure, thermal, stops, times_s, loads_N, links=(), initial=None,
             support=None):
    """Eliminate fixed relative coordinates. Support motion contributes to inertia only."""
    if set(structure)-{"nodes_m","tetrahedra","frame","fixed","materials","material_ids"}:
        raise ValueError("give P1 geometry, materials and fixed coordinates, put forces in loads_N")
    if set(thermal) != {"initial_K","reference_K"}:
        raise ValueError("give fixed thermal initial_K and reference_K")
    if any("conductance_W_K" in item for item in [*links,*stops]):
        raise ValueError("remove heat transfer for the frozen reference")
    n = len(structure["nodes_m"])
    x = _numbers(structure["nodes_m"], (n,3), "nodes_m")
    temp = _numbers(thermal["initial_K"], (n,), "initial_K")
    if min(temp) <= 0 or not 0 < thermal["reference_K"] < np.inf:
        raise ValueError("positive temperatures required")
    K,M,C,R = solid_pulse._model(structure,links,x,temp,thermal["reference_K"],None,temp)[:4]
    fixed = solid_pulse._indices(structure.get("fixed",[]),3*n,"fixed")
    free = np.setdiff1d(np.arange(3*n),fixed)
    contact = solid_pulse._Stops(stops,n)
    count = len(times_s)-1
    loads = _numbers(loads_N,(count,n,3),"loads_N").reshape(count,3*n)
    initial = initial or {}
    if set(initial)-{"relative_m","velocity_m_s"}:
        raise ValueError("give relative displacement and velocity")
    q,v = [_numbers(initial.get(k,np.zeros_like(x)),x.shape,k).ravel()
           for k in ("relative_m","velocity_m_s")]
    if np.any(q[fixed]) or np.any(v[fixed]):
        raise ValueError("start with seated restraints")
    U = np.eye(3*n)[:,free]
    size = len(free)
    m,k,c = [a[np.ix_(free,free)] for a in (M,K,C)]
    F = (loads+R)[:,free]
    G = contact.B[:,free].toarray()
    q,v = q[free],v[free]
    if support is not None:
        if set(support) != {"axis","mass_kg","stiffness_N_m","damping_Ns_m","force_N"}:
            raise ValueError("give support axis, mass, stiffness, damping and force")
        axis = _numbers(support["axis"],(3,),"axis")
        props = _numbers([support[key] for key in ("mass_kg","stiffness_N_m","damping_Ns_m")],
                         (3,),"support")
        if abs(np.linalg.norm(axis)-1)>1e-10 or props[0]<=0 or min(props[1:])<0:
            raise ValueError("unit axis, positive mass and passive support required")
        base = np.tile(axis,n)
        U = np.column_stack((base,U))
        m = U.T@M@U
        m = .5*(m+m.T)
        m[0,0] += props[0]
        k,c = [np.pad(a,((1,0),(1,0))) for a in (k,c)]
        k[0,0],c[0,0] = props[1:]
        G = np.column_stack((np.zeros(len(stops)),G))
        # Nodal loads are external. Thermal stress and relative springs
        # do no virtual work in a common translation.
        applied = _numbers(support["force_N"],(count,),"support force_N")
        F = np.column_stack((loads@base+applied,F))
        q,v = np.r_[0.,q],np.r_[0.,v]
    model = dict(mass_kg=m.tolist(), stiffness_N_m=k.tolist(), damping_Ns_m=c.tolist(),
                 force_N=F.tolist(), normals=G.tolist(), times_s=times_s,
                 gaps_m=contact.gap.tolist(), stops_N_m=contact.k.tolist(),
                 initial_m=q.tolist(), initial_m_s=v.tolist())
    return dict(frame=structure["frame"],relative_dofs=free.tolist(),
                support_dofs=U.shape[1]-size,model=model)


def solve(*, assembly, options):
    """Apply directions and optional controllers in assembled coordinates."""
    record = assemble(**assembly)
    return dict(record,**stage_continuous.solve(**record["model"],**options))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job",type=Path)
    print(json.dumps(solve(**project.loads(parser.parse_args().job.read_text())), allow_nan=False))
