"""Resolve a short loss of contact across a bath reversal."""
import json

import numpy as np

from os_physics import solve
from .shoe_restart import coupon, reference


def compare(gap_um=5.04, counts=(1, 2, 4, 8, 16, 32)):
    gap = gap_um*1e-6
    model, node = coupon(gap_m=gap)
    schedule = [(.5, 290.), (1., 320.)]
    ref = reference(model["structure"], gap_m=gap, watch=node,
                    baths=schedule, sample_s=[0., .5, 1.])

    def pressure(row):
        return row["signed_pressure_Pa"][row["nodes"].index(node)]

    report = dict(gap_um=gap_um, node=node, reference=ref, trials=[])
    for count in counts:
        model["stop_feedback"]["bath_K"] = np.repeat([290., 320.], count).tolist()
        times = np.linspace(0., 1., 2*count+1)
        row = dict(steps_per_bath=count)
        report["trials"].append(row)
        try:
            result = solve(dict(model, times_s=times.tolist(), snapshot_indices=[0, 2*count]))
        except RuntimeError as exc:
            row.update(unresolved=str(exc))
            continue
        u = result["snapshots"][0]["structure"]["displacement_m"][node][0]
        values = [5e12*(u-gap)]
        intervals = [r["stop_feedback"] for r in result["intervals"]]
        values.extend(map(pressure, intervals))
        switches = [float(t+(s-t)*a/(a-b)) for t, s, a, b in
                    zip(times, times[1:], values, values[1:]) if (a > 0) != (b > 0)]
        row.update(half_Pa=values[count], switches_s=switches,
                   heat_error_J=sum(r["heat_J"] for r in intervals)-ref["heat_J"])
        if len(switches) == len(ref["switch_s"]) == 2 and values[0] > 0 and pressure(ref["samples"][0]) > 0:
            row.update(open_s=switches[1]-switches[0],
                       errors_s=np.subtract(switches, ref["switch_s"]).tolist())
    return report


if __name__ == "__main__":
    print(json.dumps(compare(), allow_nan=False))
