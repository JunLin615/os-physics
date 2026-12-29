"""Asynchronous root translation and delayed edge drive in raw counts."""
import argparse
import json

import numpy as np
from os_physics import solve
if __package__:
    from .graded_modes import case
else:
    from graded_modes import case


def study(n):
    model = case()
    del model["audit_modes"]
    translation, edge = [row["pattern"] for row in model.pop("cross_spectrum")["inputs"]]
    model["exposure"]["windows_s"] = [[.001, .0012]*2]
    specs = {}
    for name, pattern, delay, gain in [("translation", translation, 0., .01),
                                        ("edge", edge, .000125, -.005)]:
        specs[name] = dict(source="synthetic triangle", raw_unit="count",
                           csv_text="us,raw\n-200,10\n0,10\n250,110\n625,10\n2000,10",
                           time_column="us", value_column="raw", seconds_per_tick=1.e-6,
                           zero_raw=10., clock_offset_s=delay, m_s2_per_unit=gain,
                           pattern=pattern)
    model["transient"] = dict(times_s=np.linspace(0, .0019, n+1).tolist(), acceleration_logs=specs)
    return model


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(study(32)))
    else:
        for n in (16, 32, 64):
            result = solve(study(n))["history"]
            print(json.dumps(dict(n=n, samples=len(result["times_s"]),
                                  reading_rad=result["exposures"][0]["reading_rad"],
                                  position_error_m=max(map(abs, result["acquisition"]["anchor_integration_error_m"])))))
