"""Directional response of an edited contact history on one discrete path."""
import argparse
import json

import numpy as np

from ._partition_joint import branch, correct
from .partition_edit import _sequence


class _Sweep:
    def __init__(self,steps=None):
        self.steps = [] if steps is None else steps
        self.replay = steps is not None
        self.index = 0

    def save(self,registration,ids,time,contact,u,t,r,q,j):
        self.steps.append((registration,ids,time,branch(contact),u.copy(),t.copy(),
                           r.copy(),q.copy(),j))

    def start(self,registration,ids,time):
        if self.index>=len(self.steps):
            raise ValueError("more steps in perturbed history")
        row = self.steps[self.index]
        self.index += 1
        if (row[2]!=time or not np.array_equal(ids,row[1]) or
                any(row[0][k]!=registration[k] for k in ("fixed","patches","frame"))):
            raise ValueError("changed contact schedule or registration")
        self.signature,u,t,self.r,self.q,self.j = row[3:]
        return u.copy(),t.copy()

    def check(self,contact):
        if self.signature!=branch(contact):
            raise ValueError("history perturbation changed contact branch")

    def increment(self,r,q,free):
        # Preserve the nominal nonlinear solve's residual. The incoming
        # states, including remapped memory, are already perturbed.
        return correct(self.j,r-self.r,q-self.q,free)


def _signature(case,result):
    def topology(mesh):
        return [mesh[k] for k in ("frame","tetrahedra","cell_bodies","cell_regions")]
    signature = [topology(case["reference"])]
    for edit,row in zip(case["edits"],result["history"],strict=True):
        cut = row.get("retreat",{})
        mesh = cut.get("rebuilt",edit.get("rebuilt"))
        lineage = {name:(item["retained_nodes"],item["cut_edges"])
                   for name,item in cut.get("cuts",{}).items()}
        steps = row.get("interval",{}).get("contact_steps",[])
        maps = []
        for step in steps:
            for body,record in step.get("skin_transfer",{}).items():
                chart = record.get("chart",{})
                parents = [sorted(p) for p in chart.get("parent_faces",[])]
                maps.append((body,chart.get("before_identities"),chart.get("after_identities"),parents))
        signature.append([edit["time_s"],topology(mesh),lineage,edit.get("replace"),
                          edit.get("replace_cells"),len(steps),maps])
    return signature


def _events(previous,row):
    if not previous:
        return []
    # Only report roots bracketed by two accepted samples on the same
    # target facet. Do not extrapolate beyond a lost projection.
    result = []
    for a,b in zip(previous["contact"]["samples"],row["contact"]["samples"],strict=True):
        if (a.get("gap_m",1.)<0<=b.get("gap_m",-1.) and
                all(a[k]==b[k] for k in ("source","face","quadrature","target","target_face"))):
            fraction = -a["gap_m"]/(b["gap_m"]-a["gap_m"])
            elapsed = previous["elapsed_s"]+fraction*(row["elapsed_s"]-previous["elapsed_s"])
            result.append(([a[k] for k in ("source","face","quadrature","target","target_face")],elapsed))
    return result


def _readings(result):
    for i,edit in enumerate(result["history"]):
        previous = None
        for row in edit.get("interval",{}).get("contact_steps",[]):
            structure = row["structure"]
            readings = dict(temperature_K=row["temperature_K"],
                            displacement_m=structure["displacement_m"],
                            reaction_N=structure["reaction_N"],
                            released_J=row["contact"].get("released_J",0.),
                            slip_work_J=row["contact"].get("slip_work_J",0.))
            for name in ("world_reaction_N","velocity_m_s"):
                if name in structure:
                    readings[name] = structure[name]
            transfer = {body:{k:v for k,v in record.items() if k.endswith("_J")}
                        for body,record in row.get("skin_transfer",{}).items()}
            yield i,row,readings,transfer,_events(previous,row)
            previous = row


def _path(case,result):
    """Extensive ledgers follow the actual samples of each accepted path."""
    released = slip = wear = 0.
    for i,(edit,row) in enumerate(zip(case["edits"],result["history"],strict=True)):
        steps = row.get("interval",{}).get("contact_steps",[])
        if not steps:
            continue
        pairs = edit["advance"]["follower"]["pairs"]
        stiffness = {(p["source"],p["target"]):p["friction"]["kt_Pa_m"]
                     for p in pairs if "friction" in p}
        left = result["history"][i-1]["time_s"]
        previous_time = left
        impulse = 0.
        energy = {}
        for r in steps:
            c = r["contact"]
            current = left+r["elapsed_s"]
            structure = r["structure"]
            reaction = structure.get("world_reaction_N",structure["reaction_N"])
            impulse = impulse+(current-previous_time)*np.asarray(reaction)
            power = {body:item["heat_W"] for body,item in c["bodies"].items()}
            for body,value in power.items():
                energy[body] = energy.get(body,0.)+(current-previous_time)*value
            previous_time = current
            samples = c["samples"]
            areas = {(s["source"],s["face"],s["quadrature"]):s["area_m2"] for s in samples}
            springs = 0.
            for key,a in r["state"]["anchors"]:
                if a["active"]:
                    springs += (.5*areas[tuple(key)]*stiffness[key[0],a["target"]]
                                *np.dot(a["elastic_m"],a["elastic_m"]))
            released += c.get("released_J",0.)
            slip += c.get("slip_work_J",0.)
            wear += sum(s.get("wear_m3",0.) for s in samples)
            values = dict(time_s=current,temperature_K=r["temperature_K"],
                interval_reaction_impulse_Ns=impulse.tolist(),
                contact_heat_W=power,interval_contact_J=energy.copy(),
                reaction_N=r["structure"]["reaction_N"],displacement_m=r["structure"]["displacement_m"],
                active_spring_J=float(springs),released_J=released,slip_J=slip,wear_m3=wear,
                closed_m2=c["closed_m2"],located_wear_m3=sum(v[1] for _,v in r["state"].get("wear",[])),
                transfer={body:{k:v for k,v in item.items() if k.endswith("_J")}
                          for body,item in r.get("skin_transfer",{}).items()})
            shear = {name:np.zeros(3) for name in c["bodies"]}
            for s in samples:
                if "tangential_N" in s:
                    shear[s["source"]] += s["tangential_N"]
                    shear[s["target"]] -= s["tangential_N"]
            values["shear_N"] = {name:f.tolist() for name,f in shear.items()}
            if "front" in c:
                values["front_closed_m2"] = c["front"]["closed_m2"]
                if "integrals" in c["front"]:
                    values["front_integrals"] = c["front"]["integrals"]
            if "world_reaction_N" in r["structure"]:
                values["world_reaction_N"] = r["structure"]["world_reaction_N"]
            yield i,r,values


def _paths(cases,step):
    results = [_sequence(**case) for case in cases]
    signatures = [_signature(c,r) for c,r in zip(cases,results)]
    if any(s!=signatures[0] for s in signatures[1:]):
        raise ValueError("changed path topology or contact step count")
    def slope(a,b,h):
        if isinstance(a,dict):
            if a.keys()!=b.keys():
                raise ValueError("changed path fields")
            return {k:slope(a[k],b[k],h) for k in a}
        return ((np.asarray(a)-np.asarray(b))/h).tolist()
    rows = []
    for points in zip(*[_path(c,r) for c,r in zip(cases,results)],strict=True):
        (i,r,v),(_,p,a),(_,m,b) = points
        def transitions(point):
            return {k:point[k]["sites"] for k in ("opening_root","closing_root") if k in point}
        event = transitions(r)
        for other in (p,m):
            if (transitions(other)!=event or
                    (not event and other["elapsed_s"]!=r["elapsed_s"]) or
                    other["trace_nodes"]!=r["trace_nodes"] or
                    any(other["registration"][k]!=r["registration"][k]
                        for k in ("fixed","patches","frame"))):
                raise ValueError("changed event schedule or registration")
        rows.append(dict(edit=i,nominal=v,forward=slope(a,v,step),backward=slope(v,b,step),
                         central=slope(a,b,2*step),
                         same_branch=branch(p["contact"])==branch(r["contact"])==branch(m["contact"]),
                         closing_roots=[x.get("closing_root") for x in (r,p,m)],
                         opening_roots=[x.get("opening_root") for x in (r,p,m)]))
    if not rows:
        raise ValueError("missing contact steps")
    return dict(method="paths",step=step,steps=rows)


def solve(*, nominal, plus, minus, step, method="replay"):
    """Apply endpoint Jacobians or compare three independently resolved paths."""
    if type(step) not in (float,int) or not 0<step<np.inf:
        raise ValueError("give positive scalar step")
    if method=="paths":
        if any("previous" in c for c in (nominal,plus,minus)):
            raise ValueError("supply complete histories")
        return _paths((nominal,plus,minus),step)
    if method!="replay":
        raise ValueError("choose replay or paths")
    baseline = _Sweep()
    results = []
    for case in (nominal,plus,minus):
        if "previous" in case:
            raise ValueError("supply complete histories")
        for edit in case["edits"]:
            if "advance" in edit:
                f = edit["advance"].get("follower") or {}
                if not f.get("joint") or f.get("split"):
                    raise ValueError("require joint contact and fixed quadrature")
        sweep = _Sweep(baseline.steps) if results else baseline
        result = _sequence(**case,_sweep=sweep)
        if not baseline.steps or sweep.replay and sweep.index!=len(baseline.steps):
            raise ValueError("missing contact steps")
        signature = _signature(case,result)
        if results and signature!=reference:
            raise ValueError("changed edit topology or schedule")
        reference = signature
        results.append(result)

    def difference(a,b):
        if isinstance(a,dict):
            if a.keys()!=b.keys():
                raise ValueError("inconsistent response fields")
            return {k:difference(a[k],b[k]) for k in a}
        return ((np.asarray(a)-np.asarray(b))/(2*step)).tolist()

    rows = []
    for base,pos,neg in zip(*map(_readings,results),strict=True):
        i,row,values,transfer,events = base
        openings = []
        for (key,t),(p,hi),(m,lo) in zip(events,pos[4],neg[4],strict=True):
            if not key==p==m:
                raise ValueError("changed opening bracket")
            openings.append(dict(site=key,elapsed_s=t,derivative_s=(hi-lo)/(2*step)))
        rows.append(dict(edit=i,elapsed_s=row["elapsed_s"],nominal=values,
            derivative=difference(pos[2],neg[2]),transfer=transfer,
            transfer_derivative=difference(pos[3],neg[3]),linear_openings=openings,
            replay_residual_N=max(pos[1]["residual_N"],neg[1]["residual_N"]),
            replay_residual_W=max(pos[1]["residual_W"],neg[1]["residual_W"])))
    return dict(step=step,steps=rows)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job",type=argparse.FileType("r",encoding="utf-8"))
    print(json.dumps(solve(**json.load(parser.parse_args().job)),allow_nan=False))
