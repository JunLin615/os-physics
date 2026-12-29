"""Integrate recoverable static strain energy and check virtual work."""
import numpy as np

from ._faces import _vertex_strains
from ._stiffness_law import volume_rule


def report(x,cells,records,u,material_ids,laws,delta_K,stiffness_laws,external,
           reaction,foundation_J,stops,resultants):
    # Quadratic displacement gives affine strain, thermal strain is at most
    # quadratic and stiffness affine. The energy density reaches degree five.
    bary,weights = map(np.array,zip(*volume_rule()))
    strains = _vertex_strains(x,cells,records,u)
    delta = np.zeros(len(x)) if delta_K is None else np.asarray(delta_K)
    elastic = np.empty(len(cells))
    eigen = np.empty(len(cells))
    for i,(_,_,D,_,volume) in enumerate(records):
        mid = material_ids[i]
        change = delta[cells[i]]
        d = (bary @ change)[:,None]
        alpha,law = laws[mid]
        free = d*alpha
        if law is not None:
            free += .5*d**2*law[0]
        strain = bary @ strains[i]-free
        stress = strain @ D.T
        slope = stiffness_laws[mid]
        if slope is not None:
            stress += (d-change.mean())*(strain @ slope[0].T)
        elastic[i] = .5*volume*(weights @ (stress*strain).sum(axis=1))
        eigen[i] = volume*(weights @ (stress*free).sum(axis=1))
    solid = float(elastic.sum())
    springs = sum(r["energy_J"] for r in resultants)
    # The force acts after the gap has closed. F.u includes gap*F while
    # the integral of F.du from the unloaded state does not.
    spring_work = -2*(foundation_J+springs)+sum(
        spec.get("gap_m",0.)*r["normal_force_N"] for spec,r in zip(stops,resultants))
    internal = 2*solid+float(eigen.sum())
    applied = float(external.ravel() @ u)
    constraints = float(reaction @ u)
    return dict(cell_J=elastic.tolist(),solid_J=solid,foundation_J=foundation_J,
                stop_J=springs,total_J=solid+foundation_J+springs,
                virtual_work_J=dict(internal=internal,applied=applied,constraints=constraints,
                                    springs=spring_work,imbalance=internal-applied-constraints-spring_work))


def intervals(structure, snapshots):
    """Exact conservative work between selected equilibria and endpoint-rule error."""
    from ._stops import _samples
    rows = sorted(snapshots,key=lambda row:row["index"])
    if len(rows)<2:
        return []
    stops = structure.get("stops",[])
    if stops:
        first = rows[0]["structure"]
        x = np.asarray(structure["nodes_m"])
        clipped = stops[0].get("clip_P1")
        if not clipped:
            B,area,_,patches = _samples(stops,x,structure["tetrahedra"],first.get("mid_edges"),
                                   first["dofs"])

    def displacement(state):
        return np.asarray(state["displacement_m"]+state.get("mid_displacement_m",[])).ravel()

    result = []
    for start,end in zip(rows,rows[1:]):
        a,b = start["structure"],end["structure"]
        initial,final = a["elastic_energy"],b["elastic_energy"]
        applied = final["virtual_work_J"]["applied"]-initial["virtual_work_J"]["applied"]
        solid = final["solid_J"]-initial["solid_J"]
        foundation = initial["foundation_J"]-final["foundation_J"]
        exact = initial["stop_J"]-final["stop_J"]
        per_stop = []
        if stops and clipped:
            from ._cut_stop import interval
            per_stop.append(interval(x, stops[0], a, b))
        elif stops:
            u,v = B @ displacement(a),B @ displacement(b)
            for i,(s,_,k,gap,one_way) in enumerate(patches):
                d0,d1 = u[s]-gap,v[s]-gap
                c0,c1 = (d0.clip(min=0),d1.clip(min=0)) if one_way else (d0,d1)
                estimate = -.5*k*float(area[s] @ ((c0+c1)*(d1-d0)))
                work = a["stop_resultants"][i]["energy_J"]-b["stop_resultants"][i]["energy_J"]
                switched = float(area[s] @ ((d0>0)!=(d1>0))) if one_way else 0.
                per_stop.append(dict(work_J=work,endpoint_estimate_J=estimate,
                                     endpoint_error_J=estimate-work,switched_area_m2=switched))
        # Fixed prescribed displacements and rollers do no incremental
        # work. Remaining storage change comes from the material state.
        result.append(dict(indices=[start["index"],end["index"]],
                           times_s=[start["time_s"],end["time_s"]],
                           solid_change_J=solid,applied_work_J=applied,
                           foundation_work_J=foundation,stop_work_J=exact,stops=per_stop,
                           material_contribution_J=solid-applied-foundation-exact))
    return result
