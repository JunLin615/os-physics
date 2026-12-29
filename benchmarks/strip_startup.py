"""Estimate peak sampled rotation after applying both inlet temperatures."""
import argparse
import json
from pathlib import Path

from os_physics.exchanger import solve


def case(step_s, initial=295):
    data = json.loads((Path(__file__).parents[1]/"studies/wall_strip.json").read_text())
    data.pop("axial_reference_tolerance")
    data["startup"] = dict(source="synthetic initially isothermal cooler",
                           initial_K=initial, hot_J_K=1, cold_J_K=8, wall_J_K=42,
                           times_s=[i*step_s for i in range(60//step_s+1)])
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", type=int, choices=(1,2,5,10))
    parser.add_argument("--initial", type=float, default=295)
    parser.add_argument("--layers", type=int, default=1)
    args = parser.parse_args()
    if args.emit:
        data = case(args.emit, args.initial)
        data["startup"]["wall_layers"] = args.layers
        print(json.dumps(data))
    else:
        for step in (10,5,2,1):
            data = case(step, args.initial)
            data["startup"]["wall_layers"] = args.layers
            result = solve(**data)
            history = result["startup"]
            peak = history["strip_history"][history["peak_abs_rotation_index"]]
            print(step, peak["time_s"], peak["tip_m_rad"][2],
                  result["strip"]["solution"]["displacement_m_rad"][-1][2])
