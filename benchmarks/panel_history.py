"""Build reloadable heater-jump cases from the cold-start calibration."""
import argparse
import json

from .panel_drift import study


def build(times, jumps, nz=16, ny=32, shared_time=False):
    if len(times) not in (2, 3):
        raise ValueError("use two or three reading times")
    rows = list(study(times, nz=nz, ny=ny, jumps=jumps))
    first = rows[0]
    models = {}
    for name, bias in first["bias_K"].items():
        values = {}
        for row in rows:
            a, b, c, d = row["steps_K"][name]
            for t, v, late in zip(row["times_s"], (a, b), (c, d)):
                values[t] = v
                values[t, row["jump_s"]] = late
        models[name] = dict(bias_K=bias, step_K=[values[t] for t in sorted(times)],
                            delayed_K=[[values[t, j] for t in sorted(times)] for j in jumps])
    return dict(source=f"Synthetic 0.1 W bead, ny={ny}, nz={nz}, Q2 {first['volume']}, "
                       f"excluded={first['excluded']}", models=models, times_s=sorted(times),
                jump_s=jumps, shared_time=shared_time, relative=first["relative"],
                allowance_K=first["allowance_K"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--times", nargs="+", type=float, default=[.005, .02, .1])
    parser.add_argument("--jumps", nargs="+", type=float, default=[.004, .005, .02])
    parser.add_argument("--nz", type=int, default=16)
    parser.add_argument("--ny", type=int, default=32)
    parser.add_argument("--shared-time", action="store_true")
    print(json.dumps(build(**vars(parser.parse_args())), allow_nan=False, indent=2))
