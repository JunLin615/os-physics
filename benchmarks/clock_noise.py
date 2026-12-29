"""Choose a redundant array using a synthetic initial-state scale and ADC noise."""
import argparse
import json

from os_physics.modal_design import solve
if __package__:
    from .ringdown_sampling import trial
else:
    from ringdown_sampling import trial


def study(ppm, noise_nm):
    data = trial(1, 400)
    data["state_budget_m_sqrt_kg"] = 1.e-9
    for case in data["parameter_cases"].values():
        case["sample_drift_ppm"] = dict(right=ppm)
        case["sample_std_m"] = dict(right=noise_nm*1.e-9)
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", type=float, nargs=2, metavar=("PPM", "NM"))
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(study(*args.emit)))
    else:
        for ppm, noise in [(0., 0.), (-500., 0.), (0., 4.), (-500., 4.), (-500., 10.)]:
            best = solve(**study(ppm, noise))["redundancy"]["best"]
            print(json.dumps(dict(ppm=ppm, noise_nm=noise, channels=best["channels"],
                                  rms_nm_sqrt_kg=best["worst_rms_m_sqrt_kg"]*1.e9)))
