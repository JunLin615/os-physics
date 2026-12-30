"""Cross spatial refinements and inverse contours at fixed pulse clocks."""
import argparse
from fractions import Fraction as F
import json

from os_physics.panel_partition import _range
from .panel_calibration_grid import controls
from .panel_clock import kernel
from .panel_hull import gains
from .panel_transform import invert
from .panel_volume import step


def coefficients(fit, timing, times, inverse):
    """Return gain coefficients for the same nominal lag, jump and cutoff."""
    rise = kernel(fit, inverse=inverse)
    lagged = dict(fit, lag_s=timing["lag_s"])

    def sample(age):
        return F(rise(lagged, age)) if age > 0 else F(0)

    for t in times:
        change = sample(t-timing["jump_s"])
        yield sample(t)-change, change-sample(t-timing["cutoff_s"])


def contrast(values, vertices, positive, negative):
    """Combine coefficients before projecting onto the common gain polygon."""
    keys = positive+negative
    missing = [k for k in keys if "unresolved" in values[k]]
    if missing:
        return dict(unresolved=missing)
    samples = []
    for rows in zip(*(values[k]["terms"] for k in keys), strict=True):
        a, b = (sum(column[:len(positive)])-sum(column[len(positive):])
                for column in zip(*rows, strict=True))
        samples.append(_range([x*a+y*b for x, y in vertices]))
    return dict(change_K=samples)


def study(records, refined, times=(.01, .055, .1)):
    grids = controls(records)
    if any("pulse" not in r for r in records):
        return dict(unresolved="missing calibrated pulse")
    p = records[0]["pulse"]
    if any(lo >= hi for lo, hi in zip(*grids["modes"])):
        raise ValueError("need increases in both modal counts")
    if (p["off_s"] != records[0]["timestamp_s"] or p["jitter_s"] != records[0]["jitter_s"]
            or not 0 <= p["jitter_s"] < p["off_s"] or not 0 <= p["lag_drift_s"]):
        raise ValueError("inconsistent timing settings")
    if not times or len(set(times)) != len(times) or not set(times) <= set(p["times_s"]):
        raise ValueError("need distinct recorded sample times")
    if len(refined) != 3 or any(type(n) is not int or n <= m
                                for n, m in zip(refined, grids["q2"])) or refined[2] % 4:
        raise ValueError("increase each Q2 count and fit the quarter-depth interface")
    vertices = gains(p["relative"], p["cap"])
    output = []
    for i, (sign, jump) in enumerate(((1, .009), (-1, .008))):
        a, ma, b, wb = [r["fits"][i] for r in records]
        timing = dict(lag_s=a["lag_s"]+sign*p["lag_drift_s"], jump_s=jump,
                      cutoff_s=records[0]["timestamp_s"]+sign*records[0]["jitter_s"])
        if not 0 <= min(p["jump_s"][i]) <= jump <= max(p["jump_s"][i]) <= timing["cutoff_s"]:
            raise ValueError("jump outside the pulse cell")
        if abs(F(timing["cutoff_s"])-F(records[0]["timestamp_s"])) > F(records[0]["clock_s"]):
            raise ValueError("cutoff outside clock tolerance")
        fits = dict(modal=a, modal_y=dict(a, ny=ma["ny"]), modal_z=dict(a, nz=ma["nz"]),
                    modal_yz=ma, q2=b, wire=wb)
        for k, axis in enumerate("xyz"):
            shape = list(b["q2"])
            shape[k] = refined[k]
            fits["q2_"+axis] = dict(b, q2=shape)

        values = {}
        for name, fit in fits.items():
            for method, inverse in (("euler", invert), ("parabolic", step)):
                try:
                    values[name, method] = dict(terms=list(coefficients(fit, timing, times, inverse)))
                except ArithmeticError as exc:
                    values[name, method] = dict(unresolved=str(exc))

        def difference(plus, minus):
            return contrast(values, vertices, plus, minus)

        effects = {}
        for name in fits:
            base = "modal" if name.startswith("modal") else "q2"
            row = dict(contour=difference([(name, "parabolic")], [(name, "euler")]))
            if name != base:
                for method in ("euler", "parabolic"):
                    row[method] = difference([(name, method)], [(base, method)])
                row["interaction"] = difference([(name, "parabolic"), (base, "euler")],
                                                [(name, "euler"), (base, "parabolic")])
            effects[name] = row
        for method in ("euler", "parabolic"):
            effects.setdefault("modal_interaction", {})[method] = difference(
                [("modal_yz", method), ("modal", method)], [("modal_y", method), ("modal_z", method)])
        failures = [dict(grid=k, method=m, unresolved=v["unresolved"])
                    for (k, m), v in values.items() if "unresolved" in v]
        output.append(dict(timing=timing, depth_contrast=a["depth_contrast"],
                           effects=effects, failures=failures))
    return dict(grids=grids, refined_q2=refined, times_s=times, hypotheses=output,
                relative=p["relative"], cap=p["cap"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs=4, help="modal, finer modal, Q2, finer wire")
    parser.add_argument("--refine", type=int, nargs=3, default=[24, 60, 24])
    args = parser.parse_args()
    records = []
    for path in args.files:
        with open(path, encoding="utf8") as source:
            records.append(json.load(source))
    print(json.dumps(study(records, args.refine), allow_nan=False))
