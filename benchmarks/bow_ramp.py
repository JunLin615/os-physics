"""Finite tangential spring swaps under a maintained temperature gradient."""
import json
from pathlib import Path

from os_physics._bow_ramp import integrate
from .bow_transient import matrices, transient


def ramp(case, duration_us, *, feedback=True, thermal_degree=6, lateral_degree=0, rtol=1e-9,
         assembly=matrices, reference=293.15, damping=1e6, ends_us=(.25, 1., 4.)):
    """Benchmark entry returning just the windows."""
    return integrate(case, duration_us, feedback=feedback, thermal_degree=thermal_degree,
                     lateral_degree=lateral_degree, rtol=rtol, assembly=assembly,
                     reference=reference, damping=damping, ends_us=ends_us)["windows"]


def study(p, duration_us):
    case = json.loads((Path(__file__).parents[1]/"examples/guide_bow.json").read_text())
    case["degree"] = p
    out = dict(degree=p, thermal_degree=6, duration_us=duration_us)
    for key in ("frozen", "coupled"):
        args = dict(feedback=key=="coupled", thermal_degree=6)
        rows = ramp(case, duration_us, **args)
        check = (ramp(case, duration_us, rtol=1e-10, **args) if duration_us
                 else transient(case, **args)["windows"])
        out[key] = rows
        out[key+"_max_difference_rad"] = max(abs(a["mean_change_rad"]-b["mean_change_rad"])
                                             for a, b in zip(rows, check, strict=True))
    out["feedback_rad"] = [b["mean_change_rad"]-a["mean_change_rad"]
                           for a, b in zip(out["frozen"], out["coupled"], strict=True)]
    return out


if __name__ == "__main__":
    print(json.dumps([study(p, d) for p in (3, 4) for d in (0., .125, .5, 2.)],
                     indent=2, allow_nan=False))
