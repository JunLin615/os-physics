"""Separate temperature sampling and contact impulse integration errors."""
import argparse
from fractions import Fraction as Q
import json

from benchmarks.stop_crossing import model
from os_physics import solve


def ramp(a, b):
    """Mean positive part of a linear ramp, including a crossing."""
    if a == b:
        return max(a, 0)
    return (max(b, 0)**2-max(a, 0)**2)/(2*(b-a))


def study(steps, panels):
    if type(steps) is not int or steps < 1:
        raise ValueError("use positive steps per half pulse")
    # Exact decimal dimensions of the axial model. All thermal nodes are
    # controlled and the two ends follow the same triangular pulse.
    compliance = Q(1, 500_000_000)+Q(9, 25)/350_000_000
    times = [Q(10*i, steps) for i in range(2*steps+1)]
    rise = [min(t, 20-t) for t in times]
    excess = [Q(24, 10**8)*t-Q(1, 10**6) for t in rise]
    equilibrium = [max(x, 0)/compliance for x in excess]
    # Signed approach after rebalancing. The open branch retains
    # negative free excess while the closed branch deflects the spring.
    signed = [x-Q(9, 25)*p/350_000_000 for x, p in zip(excess, equilibrium)]

    def integrate(values):
        return Q(10, steps)*sum(ramp(a, b) for a, b in zip(values, values[1:]))

    exact = integrate(excess)/compliance
    motion = integrate(signed)*500_000_000
    force = integrate(equilibrium)
    case = model()
    thermal = case["thermal"]
    thermal.pop("stop_crossings")
    temperatures = [float(300+t) for t in rise]
    thermal.update(times_s=list(map(float, times)), snapshot_indices=list(range(len(times))),
                   fixed_K=dict(left=temperatures, right=temperatures))
    case["pressure_checks"] = dict(right=dict(depth=1, time_panels=panels))
    right = solve(case)["anchors"]["right"]
    observed = [-r["normal_force_N"] for r in right["stop_history"]]
    history = right["pressure_check"]["history"]
    return dict(steps=steps, time_panels=panels, rebalanced_N_s=float(exact),
                linear_motion_N_s=float(motion), linear_force_N_s=float(force),
                motion_bias_N_s=float(motion-exact), force_bias_N_s=float(force-exact),
                field_interval_N_s=history["impulse_N_s"],
                max_sample_error_N=max(abs(x-float(y)) for x, y in zip(observed, equilibrium)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--steps", type=int, nargs="+", default=[1, 2, 4, 8, 12])
    parser.add_argument("--panels", type=int, default=4)
    args = parser.parse_args()
    for n in args.steps:
        print(json.dumps(study(n, args.panels), allow_nan=False))
