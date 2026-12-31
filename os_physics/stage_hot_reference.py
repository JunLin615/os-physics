"""Continuous initial-state variation of a stationary carriage and bolted P1 assembly."""
import argparse
from copy import deepcopy
import json
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag, expm
from scipy.optimize import brentq

from . import project, solid, solid_pulse, stage_reference, stage_return, surface_contact
from ._pulse_active import Axial
from ._pulse_faces import Faces
from .stage_stack import _numbers


def _expansion(structure, x):
    """Derivative of the P1 thermal load with respect to each nodal kelvin."""
    result = np.zeros((x.size, len(x)))
    for nodes, i in zip(structure["tetrahedra"], structure["material_ids"], strict=True):
        law = structure["materials"][i]
        volume, B, D, *_ = solid._element(x[nodes], law["E_Pa"], law["nu"], rho_kg_m3=law["rho_kg_m3"])
        load = volume * B.T @ D @ np.r_[np.ones(3), np.zeros(3)]
        dof = (3*np.asarray(nodes)[:,None]+np.arange(3)).ravel()
        result[np.ix_(dof,nodes)] += load[:,None]*law.get("alpha_per_K",0.)/4
    return result


def solve(*, job, direction, scan_s, cycles=1):
    """Propagate a signed SI direction, with transverse slack and tension events."""
    if type(cycles) is not int or cycles < 1 or not 0 < scan_s < np.inf or not direction:
        raise ValueError("give positive integer cycles, positive scan_s and a direction")
    case = deepcopy(job)
    mount = case["mount"]
    thermal, s = mount["thermal"], mount["structure"]
    initial = mount.get("initial", {})
    if (mount.pop("stops", None) != {"preload_faces": True}
            or set(initial)-{"temperature_K","tie_core_K","relative_m","velocity_m_s"}
            or set(thermal)-{"initial_K","reference_K","bath_W_K","bath_K"}
            or set(case)-{"stage","mount","name","loads"}
            or {"power_W","thermal"} & case["stage"]["motion"].keys()):
        raise ValueError("use fixed preload_faces, thermal mount and unheated bilateral carriage")
    if any(isinstance(v,dict) for law in [*s["materials"], *mount.get("links",())]
           for v in law.values()):
        raise ValueError("constant properties required")
    x = np.array(s["nodes_m"], float)
    m = len(x)
    free = np.setdiff1d(np.arange(x.size), s.get("fixed", []))
    for key in ("relative_m","velocity_m_s"):
        u = _numbers(initial.get(key,np.zeros_like(x)), x.shape, key)
        if np.any(u.ravel()[s.get("fixed",[])]):
            raise ValueError("zero initial state at restrained coordinates required")
    p = mount.pop("preload")
    face = Faces(p,s,x)
    ties = face.ties
    if not ties.cores or ties.guides or np.any(face.params[6:8]):
        raise ValueError("need bolt cores without radial guides and constant face conductance")
    ref = thermal["reference_K"]
    T0 = _numbers(thermal["initial_K"], (m,), "initial_K")
    axial = Axial(face, solid_pulse._Stops([],m), T0, ref)
    # Keep the preload face tangent, bearing masses and differential conduction.
    # Axial force is applied separately, relative to the original preload.
    p.update(_active_axial=True, state=p.get("state", ["stick"]*len(face.area)),
             conductance_W_K=surface_contact._conductance(face.area,face.params,face.p0,face.gap))
    ops = solid_pulse._model(s,mount.get("links",()),x,T0,ref,p,T0)
    if np.any(ops[2]):
        raise ValueError("solid viscous heating is nonlinear, use undamped mount")
    loads = case.get("loads")
    count = len(case["stage"]["motion"]["times_s"])-1
    if loads is None:
        loads = [{} for _ in range(count)]
    if len(loads) != count or not count:
        raise ValueError("one load per interval")
    powers = [_numbers(row.pop("power_W", np.zeros(m)), (m,), "power_W") for row in loads]
    record = stage_reference._assemble(case,cycles,ops)
    model = record["model"]
    times = _numbers(model["times_s"], (cycles*count+1,), "times_s")
    if np.any(np.diff(times) <= 0):
        raise ValueError("increasing command clock required")
    n = len(model["mass_kg"])
    a = n-len(free)
    r = len(ties.cores)
    base = np.r_[T0,[c[-1] for c in ties.cores.values()]]
    start = np.r_[_numbers(initial.get("temperature_K",T0),(m,),"temperature_K"),
                  _numbers(initial.get("tie_core_K",base[m:]),(r,),"tie_core_K")]
    bath = _numbers(thermal.get("bath_K",[ref]*m),(m,),"bath_K")
    g = _numbers(thermal.get("bath_W_K",[0.]*m),(m,),"bath_W_K")
    if min(np.r_[base,start,bath,ref]) <= 0 or np.any(g < 0):
        raise ValueError("positive K and nonnegative bath conductance required")
    H = block_diag(ops[4]+np.diag(g), np.zeros((r,r)))
    cap = np.r_[ops[5],[c[1] for c in ties.cores.values()]]
    expansion = np.zeros((len(ties.k),m+r))
    for j,(i,(trace,_,h,_)) in enumerate(ties.cores.items()):
        row = np.r_[trace.toarray().ravel(), -np.eye(r)[j]]
        H += h*np.outer(row,row)
        expansion[i,m+j] = ties.thermal[i][2]
    for i,(left,right,coefficient,_) in ties.thermal.items():
        if i not in ties.cores:
            for ids,w in (left,right):
                np.add.at(expansion[i],ids,coefficient*w/2)

    fields = record["fields"] + [f"solid/temperature_K/{i}" for i in range(m)]
    fields.extend(f"solid/tie_cores/{j}/core_K" for j in range(r))
    y = np.r_[model["initial_m"],model["initial_m_s"],start-base,1.]
    dy = np.zeros_like(y)
    for key,value in direction.items():
        field = stage_return._field(key)
        if key.startswith("mount/thermal/") or field not in fields:
            raise ValueError("vary initial state only, keeping preload equilibrium fixed")
        dy[fields.index(field)] = _numbers(value,(),key)
    if not dy.any():
        raise ValueError("nonzero direction required")

    # State [carriage & relative q, v, T-T_preload, 1].
    G = np.c_[np.zeros((len(ties.k),a)), ties.B[:,free].toarray()]
    extension = np.c_[G,np.zeros_like(G),-expansion,axial.base]
    A = np.zeros((len(y),len(y)))
    A[:n,n:2*n] = np.eye(n)
    A[n:2*n,:n] = -np.asarray(model["stiffness_N_m"])
    A[n:2*n,n:2*n] = -np.asarray(model["damping_Ns_m"])
    A[n+a:2*n,2*n:2*n+m] = _expansion(s,x)[free]
    A[2*n:-1,2*n:-1] = -H/cap[:,None]
    A[n:2*n] = np.linalg.solve(model["mass_kg"],A[n:2*n])
    influence = np.linalg.solve(model["mass_kg"],G.T)
    taut = extension@y > 0
    if np.any(extension@y == 0):
        raise ValueError("start away from a slack transition")

    def check(state):
        if np.any(base+state[2*n:-1] <= 0):
            raise ValueError("nonpositive temperature")
        u = np.zeros(x.size)
        u[free] = state[a:n]
        if not ops[6](u,np.zeros_like(u))["branch"]["within"]:
            raise ValueError("face branch changed, use nonlinear replay")

    check(y)
    samples, events = [], []
    t = 0.
    for i,end in enumerate(times[1:]):
        A[n:2*n,-1] = np.linalg.solve(model["mass_kg"],model["force_N"][i])+influence@axial.bias
        A[2*n:-1,-1] = (np.r_[powers[i%count]+g*bath,np.zeros(r)]-H@base)/cap
        while t < end:
            right = min(end,t+scan_s)
            if not right > t:
                raise ValueError("unresolved scan clock")
            L = A.copy()
            L[n:2*n] -= (influence*(ties.k*taut))@extension
            P = expm(L*(right-t))
            changed = np.flatnonzero(np.where(taut,extension@(P@y)<=0,extension@(P@y)>=0))
            if len(changed):
                roots = sorted((brentq(lambda h: extension[j]@(expm(L*h)@y),0.,right-t,
                                       xtol=np.finfo(float).tiny),int(j)) for j in changed)
                h,j = roots[0]
                if (not t < t+h < end or len(roots)>1 and roots[1][0]-h <= 16*np.spacing(t+h)):
                    raise ValueError("unresolved or simultaneous tie switch")
                right = t+h
                P = expm(L*h)
            y,dy = P@y,P@dy
            t = right
            check(y)
            if len(changed):
                rate = extension[j]@(L@y)
                if (rate if not taut[j] else -rate) <= 0:
                    raise ValueError("nontransverse tie switch")
                taut[j] = not taut[j]
                # Continuous force at zero extension gives identity saltation.
                events.append(dict(time_s=float(t),tie=j,taut=bool(taut[j]),
                                   shift_s=float(-(extension[j]@dy)/rate)))
        samples.append(dict(time_s=float(t),state=np.r_[y[:2*n],base+y[2*n:-1]].tolist(),
                            delta=dy[:-1].tolist(),tension_N=(ties.k*taut*(extension@y)).tolist(),
                            delta_tension_N=(ties.k*taut*(extension@dy)).tolist()))
    return dict(frame=record["frame"],fields=fields,core_ties=list(ties.cores),
                samples=samples,events=events,scan_s=scan_s)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job",type=Path)
    print(json.dumps(solve(**project.loads(parser.parse_args().job.read_text())),allow_nan=False))
