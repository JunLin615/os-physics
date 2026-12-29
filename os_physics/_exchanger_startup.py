"""Mixed-volume plate cooler startup followed by optional quasi-static strip recovery."""
import numpy as np

from . import solve
from ._wall_strip import strip


def startup(model, length, width, depth, k, spec, *, times_s, initial_K,
            hot_J_K, cold_J_K, wall_J_K, source, integrator="sparse_exponential"):
    n = len(model["power_W"])//3
    totals = np.array([hot_J_K, cold_J_K, wall_J_K], float)
    if totals.shape != (3,) or not np.isfinite(totals).all() or min(totals) <= 0:
        raise ValueError("positive whole-side and wall capacities required")
    if not isinstance(source, str) or not source.strip():
        raise ValueError("provide source for startup assumptions")
    initial = [initial_K]*(3*n) if np.isscalar(initial_K) else initial_K
    transient = dict(model, times_s=times_s, initial_K=initial,
                     capacity_J_K=np.repeat(totals/n, n).tolist(),
                     integrator=integrator, path_energy=True)
    thermal = solve(transient)
    out = dict(source=source, model=transient, thermal=thermal)
    # The heat exchanged with each stream need not agree before equilibrium.
    rows = []
    for history in thermal["intervals"]:
        q = history["paths"]["link_J"]
        supplied, released = sum(q[:n]), sum(q[n:2*n])
        stored = sum(history["paths"]["stored_J"][2*n:])
        rows.append(dict(hot_to_wall_J=supplied, wall_to_cold_J=released,
                         wall_change_J=stored, imbalance_J=supplied-released-stored))
    out["wall_intervals"] = rows
    if spec is not None:
        readings = []
        for time, temperatures in zip(times_s,thermal["history_K"]):
            powers = [g*(temperatures[i]-temperatures[j]) for i,j,g in model["links"][:2*n]]
            data = strip(temperatures[2*n:], powers, length, width, depth, k, **spec)
            frame = data["solution"]
            stress = np.asarray([section["normal_Pa"] for section in data["corrected_sections"]])
            readings.append(dict(time_s=time, tip_m_rad=frame["displacement_m_rad"][-1],
                                 tip_spring_N_Nm=frame["spring_N_Nm"][-1],
                                 root_reaction_N_Nm=frame["reaction_N_Nm"][0],
                                 min_normal_Pa=float(stress.min()), max_normal_Pa=float(stress.max())))
        out.update(strip_history=readings,
                   peak_abs_rotation_index=max(range(len(readings)),
                                               key=lambda i: abs(readings[i]["tip_m_rad"][2])))
    return out
