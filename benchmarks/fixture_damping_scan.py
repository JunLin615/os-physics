"""Locate discrete spatial sign changes on an ordered path of Rayleigh settings."""
import argparse
import json
from math import isfinite

from .fixture_gate_width import bounds


def scan(runs, first_s, last_s, short_s, long_s, *, error_nrad=0., budget=128):
    """Classify each stored run on the whole common timing box, retaining gaps."""
    runs = list(runs)
    if len(runs) < 2 or not 0 <= error_nrad < float("inf"):
        raise ValueError("supply a damping path and a finite nonnegative spatial error")
    fields = ("axis", "counts", "depth", "transfer_J", "mass", "substeps", "stations_m")
    out = {k: runs[0][k] for k in fields}
    out.update(trigger_s=[first_s, last_s], width_s=[short_s, long_s], error_nrad=error_nrad,
               samples=[], reversals=[])
    reference = None
    for index, run in enumerate(runs):
        if any(run[k] != out[k] for k in fields):
            raise ValueError("inconsistent spatial or temporal refinement")
        row = {k: run.get(k, 0.) for k in ("alpha_per_s", "beta_s")}
        if any(not isfinite(v) or v < 0 for v in row.values()):
            raise ValueError("invalid Rayleigh settings")
        out["samples"].append(row)
        if "unresolved" in run:
            row.update(unresolved=run["unresolved"])
            continue
        pulse = [[run["rows"][key][k] for k in ("duration_s", "pulse_steps", "first_pulse_J")]
                 for key in ("base", "time", "space", "both")]
        if reference is not None and reference != pulse:
            raise ValueError("pulse schedules differ")
        reference = pulse
        row["levels"] = []
        for j, contrast in enumerate(("space_at_coarse_time", "space_at_fine_time")):
            result = bounds(run["angle_traces"], first_s, last_s, short_s, long_s,
                            contrast=contrast, budget=budget)
            lo, hi = result["minimum_nrad"][0], result["maximum_nrad"][1]
            sign = 1 if lo > error_nrad else -1 if hi < -error_nrad else None
            steps = (2 << j)*run["substeps"]
            row["levels"].append(dict(total_steps=steps, sign=sign, envelope=result))
            if sign is None:
                continue
            if j and row["levels"][0]["sign"] == -sign:
                out["reversals"].append(dict(sample=index, total_steps=[steps//2, steps]))
            if index and "levels" in out["samples"][index-1]:
                if out["samples"][index-1]["levels"][j]["sign"] == -sign:
                    out["reversals"].append(dict(samples=[index-1, index], total_steps=steps))
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("first_s", "last_s", "short_s", "long_s"):
        p.add_argument(key, type=float)
    p.add_argument("files", nargs="+")
    p.add_argument("--error-nrad", type=float, default=0.)
    p.add_argument("--budget", type=int, default=128)
    args = vars(p.parse_args())
    runs = []
    for file in args.pop("files"):
        with open(file, encoding="utf8") as source:
            runs.append(json.load(source))
    print(json.dumps(scan(runs, **args), allow_nan=False))
