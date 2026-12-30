"""Combined spatial refinement minus the sum of one-axis changes at one gate."""
import argparse
import json

from .fixture_gate_loss import _subtract
from .fixture_gate_width import bounds
from .fixture_patch_pulse import JOINT


def compare(joint, singles, first_s, last_s, short_s, long_s, **options):
    axes = (*JOINT[joint["axis"]], "front_depth")
    if sorted(s["axis"] for s in singles) != sorted(axes):
        raise ValueError("supply exactly one isolated refinement per joint axis")
    out = dict(axis=joint["axis"], components=axes)
    for run in (joint, *singles):
        if "unresolved" in run:
            return dict(out, unresolved="incomplete coupled histories")
        for k in ("counts", "mass", "depth", "transfer_J", "substeps", "stations_m"):
            if run[k] != joint[k]:
                raise ValueError(f"mismatched {k}")
        if any(run.get(k, 0.) != joint.get(k, 0.) for k in ("alpha_per_s", "beta_s")):
            raise ValueError("mismatched damping")
        for key in ("base", "time"):
            if any(run[k][key] != joint[k][key] for k in ("rows", "angle_traces")):
                raise ValueError("inconsistent reference history")
    traces = joint["angle_traces"]
    for base, fine in (("base", "space"), ("time", "both")):
        residual = _subtract(traces[fine], traces[base])
        for run in singles:
            residual = _subtract(residual, _subtract(run["angle_traces"][fine], traces[base]))
        # Encode the residual as fine minus zero to reuse the common gate solver.
        zero = _subtract(residual, residual)
        out[base] = bounds(dict(space=residual, base=zero), first_s, last_s, short_s, long_s,
                           contrast="space_at_coarse_time", **options)
        out[base].pop("contrast", None)
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("first_s", "last_s", "short_s", "long_s"):
        p.add_argument(k, type=float)
    p.add_argument("files", nargs="+", help="joint trajectory followed by isolated changes")
    args = vars(p.parse_args())
    runs = []
    for path in args.pop("files"):
        with open(path, encoding="utf8") as stream:
            runs.append(json.load(stream))
    print(json.dumps(compare(runs[0], runs[1:], **args), allow_nan=False))
