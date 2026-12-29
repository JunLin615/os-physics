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
