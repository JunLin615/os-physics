"""Two synthetic thermometers with equal bath response but different heat loading."""
import argparse
import json
import math

from os_physics import solve
from os_physics.thermometer import readout


def model(probe_J_K):
    if not 0 < probe_J_K < math.inf:
        raise ValueError("use positive finite probe heat capacity")
    return dict(kind="thermal", metadata=dict(source="synthetic insulated coupon and probe",
                                              nodes=["coupon", "probe"]),
                capacity_J_K=[2., probe_J_K], links=[[0, 1, probe_J_K/2]],
                power_W=[0., 0.], extra_power_W=[[2.6, 0.], [0., 0.]], fixed_K={},
                initial_K=[300., 300.], times_s=[0., 10., 14.], integrator="exponential",
                path_energy=True)


def compare(probe_J_K):
    data = model(probe_J_K)
    result = solve(data)
    bare = [300., 313., 313.]
    passive = readout(data["times_s"], bare, source="same bath calibration",
                      tau_s=2., windows_s=[[0., 10.]])
    total = 2+probe_J_K
    rate = total/4  # G (1/C_coupon + 1/C_probe)
    rows = []
    for i, t in enumerate((10., 14.), 1):
        coupon, probe = result["history_K"][i]
        # Energy fixes the weighted mean. The temperature difference
        # follows a scalar forced decay, with forcing removed at 10 s.
        gap = 1.3*(-math.expm1(-10*rate))/rate*math.exp(-rate*(t-10))
        reference = 300+26/total-2*gap/total
        rows.append(dict(time_s=t, bare_K=bare[i], passive_K=passive["history_K"][i],
                         coupon_K=coupon, probe_K=probe, disturbance_K=coupon-bare[i],
                         lag_K=probe-coupon, reference_error_K=probe-reference,
                         probe_input_J=result["intervals"][i-1]["paths"]["link_J"][0]))
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", type=float, metavar="PROBE_J_K")
    args = parser.parse_args()
    if args.emit is not None:
        print(json.dumps(model(args.emit)))
    else:
        for capacity in (.01, .4):
            print(json.dumps(dict(probe_J_K=capacity, rows=compare(capacity))))
