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


def solve(*, nominal, plus, minus, step):
    """Apply nominal endpoint Jacobians to two signed history perturbations."""
    if type(step) not in (float,int) or not 0<step<np.inf:
        raise ValueError("give positive scalar step")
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
