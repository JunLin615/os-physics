"""Synthetic two-material pulse with a warm start and nonlinear heat losses."""
import json
import sys
from pathlib import Path
from os_physics import solve


def combined():
    from benchmarks.named_pulse import coupon
    model = coupon(2, 4)
    model["thermal"].update(
        capacity_law=dict(reference_K=dict(B=310, A=300),
                          slope_J_m3K2=dict(B=-20000, A=10000),
                          range_K=dict(A=[280, 340], B=[280, 340])),
        thermal_baths=dict(heater=dict(bath_K=301, h_W_m2K=50)),
        radiation=dict(heater=dict(emissivity=.8, surroundings_K=295)),
        initial_K=dict(frame="bench", axes_m=dict(x=[0, .02]), values_K=[300, 304]))
    return model


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    model = combined()
    if "--emit" in sys.argv:
        print(json.dumps(model))
    else:
        for key in ("capacity_law", "conductivity_law", "radiation", "thermal_baths", None):
            case = combined()
            if key:
                del case["thermal"][key]
            r = solve(case)["fields"]
            t = r["thermometers"]["offset"]["history_K"]
            print(json.dumps(dict(omit=key, switch_K=t[4], final_K=t[-1],
                                  stored_J=sum(row["stored_J"] for row in r["intervals"]),
                                  max_imbalance_J=max(abs(row["imbalance_J"]) for row in r["intervals"]))))
