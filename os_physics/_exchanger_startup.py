"""Mixed-volume plate cooler startup followed by optional quasi-static strip recovery."""
import numpy as np

from . import solve
from ._wall_strip import strip


def _layers(model, n, count, length, width, depth, k, films):
    area = length*width/n
    # First wall block is adjacent to the cold stream, last to the hot.
    start = 2*n
    end = start+(count-1)*n
    gh,gc = [area/(1/h+depth/(2*count*k)) for h in films]
    links = [[i,end+i,gh] for i in range(n)]+[[start+i,n+i,gc] for i in range(n)]
    links += [[i+n,i,k*area*count/depth] for i in range(start,end)]
    links += [[i+m*n,j+m*n,g/count] for m in range(count) for i,j,g in model["links"][2*n:]]
    return dict(model, links=links, power_W=[0.]*(n*(2+count)))


def startup(model, length, width, depth, k, spec, films, *, times_s, initial_K,
            hot_J_K, cold_J_K, wall_J_K, source, integrator="sparse_exponential", wall_layers=1, inertia=None):
    n = len(model["power_W"])//3
    totals = np.array([hot_J_K, cold_J_K, wall_J_K], float)
    if totals.shape != (3,) or not np.isfinite(totals).all() or min(totals) <= 0:
        raise ValueError("positive whole-side and wall capacities required")
    if not isinstance(source, str) or not source.strip():
        raise ValueError("provide source for startup assumptions")
    if type(wall_layers) is not int or wall_layers < 1:
        raise ValueError("wall_layers must be a positive integer")
    if wall_layers > 1:
        model = _layers(model, n, wall_layers, length, width, depth, k, films)
    capacities = np.r_[totals[:2], np.full(wall_layers, wall_J_K/wall_layers)]
    initial = [initial_K]*len(model["power_W"]) if np.isscalar(initial_K) else initial_K
    transient = dict(model, times_s=times_s, initial_K=initial,
                     capacity_J_K=np.repeat(capacities/n, n).tolist(),
                     integrator=integrator, path_energy=True)
    thermal = solve(transient)
    out = dict(source=source, model=transient, thermal=thermal, wall_layers=wall_layers)
    # The heat exchanged with each stream need not agree before equilibrium.
    rows = []
    for history in thermal["intervals"]:
        q = history["paths"]["link_J"]
        supplied, released = sum(q[:n]), sum(q[n:2*n])
        stored = sum(history["paths"]["stored_J"][2*n:])
        rows.append(dict(hot_to_wall_J=supplied, wall_to_cold_J=released,
                         wall_change_J=stored, imbalance_J=supplied-released-stored))
    out["wall_intervals"] = rows
    if inertia is not None and spec is None:
        raise ValueError("strip inertia requires wall_strip")
    if spec is not None:
        readings = []
        equilibrium, reactions, stresses = [], [], []
        for time, temperatures in zip(times_s,thermal["history_K"]):
            powers = [g*(temperatures[i]-temperatures[j]) for i,j,g in model["links"][:2*n]]
            data = strip(temperatures[2*n:], powers, length, width, depth, k, **spec)
            frame = data["solution"]
            stress = [np.asarray(section["normal_Pa"]) for section in data["corrected_sections"]]
            if inertia is not None:
                stresses.append([row[[0,-1]] for row in stress])
                equilibrium.append(frame["displacement_m_rad"])
                reactions.append(frame["reaction_N_Nm"])
            readings.append(dict(time_s=time, tip_m_rad=frame["displacement_m_rad"][-1],
                                 tip_spring_N_Nm=frame["spring_N_Nm"][-1],
                                 root_reaction_N_Nm=frame["reaction_N_Nm"][0],
                                 min_normal_Pa=float(min(row.min() for row in stress)),
                                 max_normal_Pa=float(max(row.max() for row in stress))))
        out.update(strip_history=readings,
                   peak_abs_rotation_index=max(range(len(readings)),
                                               key=lambda i: abs(readings[i]["tip_m_rad"][2])))
        if inertia is not None:
            from ._strip_inertia import motion
            sections = (data["corrected_sections"][0]["y_m"], stresses)
            out["inertia"] = motion(times_s, data["model"], equilibrium, reactions, sections, **inertia)
    return out
