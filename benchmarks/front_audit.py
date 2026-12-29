"""Check moving P1 shoe fronts on the deformed solution of each thermal step."""
import json

from os_physics import solve
from os_physics.contact_heat import front
from .free_shoe import case


def request(width=2, steps=4, depth=0, layers=2):
    data = case(layers, steps, depth)
    data["parts"]["bar"]["shape"][1] = width
    data["source"] = "Synthetic tilted shoe with free interior rows"
    data["thermal"]["snapshot_indices"] = list(range(steps+1))
    return data


def audit(width=2, steps=4, depth=0, layers=2):
    result = solve(request(width, steps, depth, layers))
    mesh = result["case"]["structure"]
    fields = result["fields"]
    rows = fields["intervals"]
    states = [s["structure"] for s in fields["snapshots"]]
    clip = [front(mesh["nodes_m"], mesh["stops"][0], s["displacement_m"], t, 300., .0004)
            for s, t in zip(states, fields["history_K"])]
    stops = [s["stop_resultants"][0] for s in states]
    feedback = [r["stop_feedback"] for r in rows]
    heat = sum(r["heat_J"] for r in feedback)
    work = sum(r["stop_work_J"] for r in fields["mechanical_intervals"])
    return dict(width=width, steps=steps, depth=depth, layers=layers,
                area_mm2=[r["active_area_m2"]*1e6 for r in clip], heat_J=heat,
                heat_minus_cut_J=heat-sum(r["heat_W"] for r in clip[1:])/steps,
                work_minus_cut_J=work+clip[-1]["energy_J"]-clip[0]["energy_J"],
                peak_force_error_N=max(abs(c["compression_N"]+s["normal_force_N"])
                                       for c, s in zip(clip, stops)),
                peak_feedback_error_N=max(abs(s["normal_force_N"]+r["compression_N"])
                                          for s, r in zip(stops[1:], feedback)),
                balance_J=heat+sum(r["stored_J"] for r in rows),
                peak_iterations=max(len(r["trace_Pa"]) for r in feedback))


if __name__ == "__main__":
    for width, steps, depth in [(1, 4, 0), (2, 4, 0), (2, 4, 1), (2, 4, 2),
                                (2, 8, 2), (4, 4, 2)]:
        try:
            print(json.dumps(audit(width, steps, depth)))
        except RuntimeError as exc:
            print(json.dumps(dict(width=width, steps=steps, depth=depth, unresolved=str(exc))))
