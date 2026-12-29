"""Compare shared and independent sampling clocks at equal per-channel jitter."""
import argparse
import json
import numpy as np

from os_physics.modal_design import solve
if __package__:
    from .clock_noise import study
else:
    from clock_noise import study


def comparison(duration_ms, shared_us, independent_us):
    data = study(-500, 4.)
    data["redundancy"]["max_joint_gain"] = .3
    data["ringdown"]["windows_s"] = [[(1+16*i)*.001, (1+16*i+duration_ms)*.001]
                                      for i in range(16)]
    for case in data["parameter_cases"].values():
        case["sample_times_s"] = (np.arange(1, 250)*.001).tolist()
        case["shared_jitter_s"] = shared_us*1.e-6
        case["channel_jitter_s"] = {name: independent_us*1.e-6 for name in data["channels"]}
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", type=float, nargs=3, metavar=("MS", "COMMON_US", "LOCAL_US"))
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(comparison(*args.emit)))
    else:
        for ms in (1, 4, 8):
            for common, local in ((0, 0), (350, 0), (0, 350)):
                result = solve(**comparison(ms, common, local))["redundancy"]
                best = result["best"]
                print(json.dumps(dict(ms=ms, shared_us=common, local_us=local,
                                      feasible=result["within_joint_limit"],
                                      rms_nm_sqrt_kg=best and best["worst_rms_m_sqrt_kg"]*1.e9)))
