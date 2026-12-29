"""Time refinement of prescribed and thermally coupled sliding histories."""
import numpy as np

from . import solve
from .sliding import _bath_steps


def _refine(case, subdivisions):
    t = np.asarray(case["times_s"], float)
    times = np.r_[np.linspace(t[:-1], t[1:], subdivisions, endpoint=False, axis=1).ravel(), t[-1]]
    result = dict(case, times_s=times.tolist())
    for name in ("closure_m", "a_m", "b_m"):
        values = np.asarray(case[name], float)
        result[name] = np.column_stack([np.interp(times, t, column) for column in values.T]).tolist()
    network = case.get("network")
    if network:
        index = np.repeat(np.arange(len(t)-1), subdivisions)
        result["network"] = _bath_steps(network, len(t)-1, index)
        if "extra_power_W" in network:
            result["network"]["extra_power_W"] = np.asarray(network["extra_power_W"])[index].tolist()
    return result


def _run(case):
    output = solve(case)
    if "thermal_feedback" in output:
        fb = output["thermal_feedback"]
        if fb["status"] != "converged":
            raise ValueError(f"sliding refinement needs converged feedback, got {fb['status']}")
        return fb["replay"]
    return output


def compare(case, subdivisions=2):
    """Compare two sampled closure histories on common times. Differences are fine minus coarse."""
    if case.get("kind") != "sliding" or case.get("closure_m") is None:
        raise ValueError("sliding refinement requires a sliding case with closure_m")
    if type(subdivisions) is not int or subdivisions < 2:
        raise ValueError("subdivisions must be an integer of at least two")
    coarse = _run(case)
    refined = _refine(case, subdivisions)
    fine = _run(refined)

    def summarize(data, output):
        rows = output["history"]
        duration = np.diff(data["times_s"]) @ np.array([row["contact_fraction"] for row in rows])
        result = dict(events=output["contact_events"], duration_s=duration.tolist(),
                      dissipation_J=sum(row["dissipated_J"] for row in rows))
        if "energy" in output:
            result["energy"] = output["energy"]["total"]
        return result

    base, split = summarize(case, coarse), summarize(refined, fine)
    changes = []
    for point, (before, after) in enumerate(zip(base["duration_s"], split["duration_s"])):
        a, b = [[e for e in run["events"] if e["point"] == point] for run in (base, split)]
        match = [e["transition"] for e in a] == [e["transition"] for e in b]
        timings = [y["time_s"]-x["time_s"] for x, y in zip(a, b)] if match else None
        changes.append(dict(point=point, same_sequence=match, delta_event_s=timings,
                            delta_duration_s=after-before))
    result = dict(frame=case["frame"], source=case["source"], subdivisions=subdivisions,
                  coarse=base, fine=split, changes=changes,
                  delta_dissipation_J=split["dissipation_J"]-base["dissipation_J"])
    if "thermal" in coarse:
        delta = np.array(fine["thermal"]["history_K"][::subdivisions])-coarse["thermal"]["history_K"]
        result.update(common_times_s=case["times_s"], delta_temperature_K=delta.tolist(),
                      peak_abs_delta_K=float(np.max(abs(delta))))
    return result
