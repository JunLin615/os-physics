"""Compare thermal-layer contrasts across solve tolerances at the same trigger."""
import argparse
from fractions import Fraction
import json

from os_physics.panel_partition import _range
from .fixture_gate import slide
from .fixture_gate_zeros import locate
from .fixture_pressure_time import _pairs


def compare(coarse, fine, other_coarse, other_fine, first=0., last=1.e-6, width=1.e-6,
            tolerance_s=1.e-16, tolerance_nrad=1.e-15):
    """Compare the saved contrasts. No estimate of distance to the exact solution."""
    cases = (coarse, fine, other_coarse, other_fine)
    keys = ("substeps", "depth", "alpha_per_s", "beta_s")
    if any(coarse[k] != other_coarse[k] for k in keys):
        raise ValueError("change only stopping tolerances")
    settings = [{k: r[k] for k in ("tolerance_N", "tolerance_K")} for r in cases]
    out = dict(settings=settings)
    if any("unresolved" in r for r in cases):
        return dict(out, unresolved=[r.get("unresolved") for r in cases])
    _, original, replay, live = _pairs(coarse, fine)
    _, other_original, other_replay, other_live = _pairs(other_coarse, other_fine)

    def change(a, b):
        traces = dict(base=a[0], space=a[1], time=b[0], both=b[1])
        return slide(traces, first, last, width, tolerance_nrad=tolerance_nrad)

    def difference(a, b):
        shift = change(a, b)
        roots = [locate(dict(base=x, space=y), first, last, width,
                        contrast="space_at_coarse_time", tolerance_s=tolerance_s)
                 for x, y in (a, b)]
        row = dict(change=shift, roots=roots)
        if any(len(r["zeros"]) != 1 or r["zeros"][0]["kind"] != "crossing"
               or r["endpoint_signs"] != [1, -1] for r in roots):
            return dict(row, unresolved="need a single descending crossing on both paths")
        (l0, h0), (l1, h1) = (map(Fraction, r["zeros"][0]["trigger_s"]) for r in roots)
        row.update(zero_shift_s=_range([l1-h0, h1-l0]))
        if "unresolved" in shift:
            row.update(unresolved=shift["unresolved"])
        return row

    paths = dict(replay=difference(replay, other_replay), live=difference(live, other_live))
    out.update(paths=paths, original_change=change(original, other_original))
    if "unresolved" in out["original_change"] or any("unresolved" in row for row in paths.values()):
        out.update(unresolved="incomplete stopping comparison")
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("files", nargs=4, help="reference coarse/fine, alternative coarse/fine")
    p.add_argument("--tolerance-s", type=float, default=1.e-16)
    p.add_argument("--tolerance-nrad", type=float, default=1.e-15)
    args = vars(p.parse_args())
    cases = []
    for filename in args.pop("files"):
        with open(filename) as stream:
            cases.append(json.load(stream))
    print(json.dumps(compare(*cases, **args), allow_nan=False))
