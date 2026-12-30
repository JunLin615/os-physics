"""Paired pulse differences at identical timing samples and gain settings."""
import argparse
from fractions import Fraction as F
import json

from os_physics.panel_partition import _range
from .panel_hull import gains


def change(base, refined, reference_s):
    """Bound raw and baseline-subtracted changes on saved endpoint tables."""
    if any("pulse" not in record for record in (base, refined)):
        return dict(unresolved="missing calibrated pulse",
                    status=[r.get("skipped", r.get("unresolved")) for r in (base, refined)])
    for field in ("observations_K", "allowance_K", "clock_s", "timestamp_s"):
        if base[field] != refined[field]:
            raise ValueError("calibration or clock changed")
    a, b = base["pulse"], refined["pulse"]
    for key in ("times_s", "models", "jump_s", "off_s", "jitter_s", "lag_drift_s",
                "cap", "relative", "allowance_K"):
        if a[key] != b[key]:
            raise ValueError("incompatible pulse schedule or gains")
    times = a["times_s"]
    if len(set(times)) != len(times) or reference_s not in times:
        raise ValueError("need distinct times including a reference")
    anchor = times.index(reference_s)
    vertices = gains(a["relative"], a["cap"])
    results = []
    for i, name in enumerate(a["models"]):
        left, right = (r["fits"][i] for r in (base, refined))
        if any(left[k] != right[k] for k in ("lag_s", "wire_J_K", "depth_contrast")):
            raise ValueError("physical hypothesis changed")
        values = []
        expected = {(left["lag_s"]+s*a["lag_drift_s"], a["off_s"]+t*a["jitter_s"])
                    for s in (-1, 1) for t in (-1, 1)}
        if {(x["lag_s"], x["off_s"]) for x in a["endpoints"][i]} != expected:
            raise ValueError("incomplete endpoint coverage")
        for x, y in zip(a["endpoints"][i], b["endpoints"][i], strict=True):
            if (x["lag_s"], x["off_s"]) != (y["lag_s"], y["off_s"]):
                raise ValueError("mismatched lag or cutoff")
            def delta(u, v):
                return [F(q)-F(p) for p, q, _ in zip(u, v, times, strict=True)]
            step = delta(x["step_K"], y["step_K"])
            delayed = [delta(u, v) for u, v in zip(x["delayed_K"], y["delayed_K"], strict=True)]
            for jump, _ in zip(delayed[:-1], a["jump_s"][i], strict=True):
                for pre, post in vertices:
                    values.append([pre*(s-j)+post*(j-c) for s, j, c in zip(step, jump, delayed[-1])])
        samples = [dict(time_s=t, change_K=_range([row[k] for row in values]),
                        contrast_change_K=_range([row[k]-row[anchor] for row in values]))
                   for k, t in enumerate(times)]
        results.append(dict(model=name, samples=samples))
    return dict(reference_s=reference_s, results=results)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("reference_s", type=float)
    p.add_argument("files", nargs=2)
    args = p.parse_args()
    records = []
    for file in args.files:
        with open(file, encoding="utf8") as stream:
            records.append(json.load(stream))
    print(json.dumps(change(*records, args.reference_s), allow_nan=False))
