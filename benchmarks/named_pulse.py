"""Regenerate a bonded two-material coupon without carrying node indices."""
import json
from pathlib import Path
import sys

from os_physics import solve


def coupon(n, steps):
    original = Path(__file__).parents[1]/"examples/thermal_parts.json"
    model = json.loads(original.read_text())
    for part in model["parts"].values():
        part["shape"] = [n, n, n]
    sensor = dict(anchor="heater", frame="bench", triangles=[[0, 1, 2]],
                  nodes_m=[[.02, .001, .001], [.02, .001, .007], [.02, .008, .001]],
                  response=[1, 1, 2])
    model["thermal"].update(
        initial_K=300, times_s=[10*i/steps for i in range(2*steps+1)],
        power_scale=[1]*steps+[0]*steps, pose_indices=[steps, 2*steps],
        capacity_J_m3K={"B": 2e6, "A": 1e6}, thermometers=dict(offset=sensor),
        conductivity_law=dict(reference_K={"B": 300, "A": 300},
                              range_K={"A": [280, 350], "B": [280, 350]},
                              slope_W_mK2={"B": -.02, "A": .1}))
    return model


def reference(n):
    """Independent 1D cell-centred finite volumes for this fixed coupon."""
    import numpy as np
    from scipy.integrate import solve_ivp
    from scipy.sparse import diags

    dx, area = .01/n, 1e-4
    capacity = dx*area*np.repeat([1e6, 2e6], n)
    pattern = diags([1., 1., 1.], [-1, 0, 1], shape=(2*n, 2*n))

    def advance(rise, watts):
        def rhs(t, v):
            k = np.r_[10+.1*v[:n], 5-.02*v[n:]]
            # Positive heat flow towards the sink at x=0.
            interior = 2*area*np.diff(v)/(dx*(1/k[:-1]+1/k[1:]))
            flows = np.r_[2*area*v[0]*k[0]/dx, interior, watts]
            return np.diff(flows)/capacity

        result = solve_ivp(rhs, (0, 10), rise, method="BDF", rtol=1e-9, atol=1e-11,
                           jac_sparsity=pattern)
        if not result.success:
            raise RuntimeError(result.message)
        return result.y[:, -1]

    hot = advance(np.zeros(2*n), 1.)
    cold = advance(hot, 0.)
    # One-sided surface limits just before switch and after cooling.
    return 300+hot[-1]+dx/(2*area*(5-.02*hot[-1])), 300+cold[-1]


if __name__ == "__main__":
    if "--emit" in sys.argv:
        print(json.dumps(coupon(2, 8)))
    else:
        for cells in (40, 80, 160):
            hot, cold = reference(cells)
            print(json.dumps(dict(cells_per_part=cells, switch_K=hot, final_K=cold)))
        for n, steps in [(1, 8), (2, 8), (2, 16), (3, 16)]:
            report = solve(coupon(n, steps))["fields"]
            readings = report["thermometers"]["offset"]["history_K"]
            print(json.dumps(dict(n=n, steps=steps, switch_K=readings[steps], final_K=readings[-1],
                                  max_imbalance_J=max(abs(row["imbalance_J"])
                                                      for row in report["intervals"]))))
