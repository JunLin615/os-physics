"""Free-energy and time-step diagnostics for a synthetic cooling coupon."""
import json

from scipy.optimize import brentq

from os_physics import solve
from .cut_shoe import case


def compare(steps, uniform=False):
    data = case(1 if uniform else 2, steps)
    if uniform:
        # Prescribed tilt, one temperature. Eliminate the stress analytically:
        # (2 - 56e-6 T) dT/dt = -0.3969 (T - 300).
        from math import log
        model = solve(case(1, 1))["case"]
        model.update(times_s=data["thermal"]["times_s"],
                     snapshot_indices=list(range(steps+1)))
        model["isothermal_groups"] = [list(range(len(model["initial_K"])))]
        fields = solve(model)
        exact = brentq(lambda t: (2-56e-6*300)*log(10/(t-300))-56e-6*(310-t)-.3969,
                       301., 310.)
    else:
        fields = solve(data)["fields"]
    rows = [r["stop_feedback"] for r in fields["intervals"]]
    totals = {k: sum(r["energy_change"][k] for r in rows) for k in rows[0]["energy_change"]}
    heat = sum(r["heat_J"] for r in rows)
    work = sum(m["stops"][0]["endpoint_error_J"] for m in fields["mechanical_intervals"])
    result = dict(steps=steps, uniform=uniform, heat_J=heat, **totals,
                  universe_entropy_J_K=totals["entropy_J_K"]+heat/300, work_error_J=work)
    if uniform:
        result["time_error_K"] = fields["temperature_K"][0]-exact
    return result


if __name__ == "__main__":
    for uniform in (True, False):
        for steps in (1, 2, 4, 8, 16):
            print(json.dumps(compare(steps, uniform)))
