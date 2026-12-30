"""Swap inverse Laplace contours on the same calibration grids and refit."""
import argparse
from fractions import Fraction as F
import json

from os_physics.panel_partition import _range
from .panel_clock import kernel
from .panel_contour_bound import panel_budget
from .panel_joint_readout import calibration_slopes, joint, pulse_steps
from .panel_patch import response
from .panel_transform import invert
from .panel_volume import model, step


def alternate(fit, bead, rejected):
    """Keep the physical transfer function and change the inversion formula."""
    settings = dict(rejected=rejected, depth_contrast=fit["depth_contrast"],
                    wire_J_K=fit["wire_J_K"], lag_s=fit["lag_s"])
    if "q2" in fit:
        transform = model(*fit["q2"], cells=fit["cells"], bead=bead, **settings)
        inverse = invert
    else:
        transform = response(fit["ny"], fit["nz"], (0., .5), to_bead=bead, **settings)
        inverse = step
    switch, short = inverse(transform, .1), inverse(transform, .02)
    return dict(switch=switch, short=short, final=inverse(transform, .2)-switch,
                cooling=inverse(transform, .04)-short)


def audit(calibration, records):
    if ("tables_K" not in calibration or len(calibration["tables_K"]) != 2
            or len(records) != 2 or any(len(r.get("fits", [])) != 2 for r in records)):
        return dict(unresolved="need both hypotheses on two grids", rows=[])
    rows = []
    for i, group in enumerate(calibration["tables_K"]):
        for j, (table, record) in enumerate(zip(group, records, strict=True)):
            fit = record["fits"][i]
            for k, channel in enumerate(("solid", "bead", "rejected")):
                row = dict(hypothesis=i, grid=j, channel=channel,
                           alternate="Euler" if "q2" in fit else "parabolic")
                try:
                    values = alternate(fit, float(k == 1), float(k == 2))
                except ArithmeticError as exc:
                    rows.append(dict(row, unresolved=str(exc)))
                    continue
                for name, value in values.items():
                    original = table[name][k]
                    delta = F(value)-F(original)
                    rows.append(dict(row, reading=name, original_K=original, alternate_K=value,
                                     change_K=_range([delta])))
    return _report(rows)


def _report(rows):
    if not rows or any("unresolved" in row for row in rows):
        return dict(rows=rows, unresolved="incomplete contour comparison")
    def difference(row):
        return abs(F(row["alternate_K"])-F(row["original_K"]))
    peak = max(rows, key=difference)
    return dict(rows=rows, peak=peak, discrepancy_K=_range([difference(peak)]))


def pulse_audit(records, selected):
    """Swap contours on all three single-path step terms of a selected schedule."""
    rows = []
    for i, timing in enumerate(selected):
        for j, record in enumerate(records):
            fit = dict(record["fits"][i], lag_s=timing["lag_s"])
            meta = dict(hypothesis=i, grid=j, alternate="Euler" if "q2" in fit else "parabolic")
            try:
                rise = kernel(fit, inverse=invert if "q2" in fit else step)
                data, index = pulse_steps(record, i, timing)
                terms = (("start", 0., data["step_K"]),
                         ("jump", timing["jump_s"], data["delayed_K"][index]),
                         ("cutoff", timing["cutoff_s"], data["delayed_K"][-1]))
                for name, onset, values in terms:
                    for t, value in zip(record["pulse"]["times_s"], values, strict=True):
                        alternate = rise(fit, t-onset) if t > onset else 0.
                        rows.append(dict(meta, term=name, onset_s=onset, sample_s=t,
                                         original_K=value, alternate_K=alternate,
                                         change_K=_range([F(alternate)-F(value)])))
            except ArithmeticError as exc:
                rows.append(dict(meta, unresolved=str(exc)))
    return _report(rows)


def study(calibration, records, widths, *, pulse=False, quadrature=False):
    if quadrature and not pulse:
        raise ValueError("quadrature budget requires both contour comparisons")
    widths = tuple(widths)
    if not widths:
        raise ValueError("specify at least one half separation radius")
    out = audit(calibration, records)
    if "unresolved" in out:
        return out
    slope = max(max(calibration_slopes(f["depth_contrast"]).values())
                for record in records for f in record["fits"])
    out["fits"] = []

    def refit(width, allowance, cost=1e-6):
        return joint(calibration, records, .00015, jumps=(.009, .008), fraction_allowance=0.,
                     neighborhood_radii=(5e-8, 5e-8, 1e-5, 5e-8, cost),
                     spread_uncertainty=(width, slope), causal=True, calibration_step_K=allowance)

    for width in widths:
        for allowance in (0., out["discrepancy_K"][1]):
            out["fits"].append(dict(spread_radius_s=width, calibration_step_K=allowance,
                                    result=refit(width, allowance)))
    if pulse:
        selected = out["fits"][0]["result"].get("selected", [])
        if len(selected) != 2:
            return dict(out, unresolved="no complete timing pair")
        report = out["pulse"] = pulse_audit(records, selected)
        if "unresolved" in report:
            return dict(out, unresolved="incomplete pulse contour comparison")
        # Keep the existing 1 µK assumption. Add the observed contour
        # discrepancy as a separate sensitivity, rounding the sum up.
        cost = _range([F(1e-6)+F(report["discrepancy_K"][1])])[1]
        for width in widths:
            allowance = out["discrepancy_K"][1]
            result = refit(width, allowance, cost)
            out["fits"].append(dict(spread_radius_s=width, calibration_step_K=allowance,
                                    pulse_step_K=cost, result=result))
        if quadrature:
            budget = out["exact_transform_quadrature"] = panel_budget()
            calibration_cost = _range([F(out["discrepancy_K"][1])
                                       +F(budget["calibration"]["total_K"][1])])[1]
            step_cost = _range([F(cost)+F(budget["pulse"]["total_K"][1])])[1]
            for width in widths:
                out["fits"].append(dict(spread_radius_s=width, calibration_step_K=calibration_cost,
                                        pulse_step_K=step_cost, with_quadrature=True,
                                        result=refit(width, calibration_cost, step_cost)))
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("files", nargs=3, help="shared calibration and the two pulse files")
    p.add_argument("--quadrature", action="store_true")
    p.add_argument("--pulse", action="store_true")
    p.add_argument("--widths", type=float, nargs="+", default=[9.8e-6, 9.9e-6])
    args = p.parse_args()
    data = []
    for path in args.files:
        with open(path, encoding="utf8") as stream:
            data.append(json.load(stream))
    print(json.dumps(study(data[0], data[1:], args.widths, pulse=args.pulse or args.quadrature,
                           quadrature=args.quadrature), allow_nan=False))
