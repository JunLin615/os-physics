"""Generate independent synthetic cold/hot calibration and a third bath."""
import json

from benchmarks.tank_bath import generate


def case():
    runs = []
    for temp in (300.,320.,296.):
        data,rows = generate(ambient=temp)
        runs.append(dict(bath_K=temp,wall_K=[r[1] for r in rows[1:]],
                         probe_K=[r[2] for r in rows[1:]]))
    rates = [[1,3,2,2]*2+[1,3,5,2,1,1,4,3,1],[3,1,2]*4+[3,4,1,2,3]]
    return dict(source="synthetic independent temperature ODE, exact feeds",
                fluid=data["fluid"],times_s=data["times_s"],initial_K=310.,
                inlet_K=[300.,320.],rates_kg_s=[[v*.001 for v in r] for r in rates],
                sigma_K=[.02,.02],training=runs[:2],holdout=runs[-1],
                bounds=dict(inventory_kg=[.002,.03],capacity_J_K=[2.,12.],
                            conductance_W_K=[.5,6.],response_s=[.1,1.],loss_W_K=[.002,.2]),
                probabilities=[.5,.2,.3],bath_shifts_K=[[0,0,0],[.2,.2,.2],[-.2,.2,0]])


if __name__=="__main__":
    print(json.dumps(case()))
