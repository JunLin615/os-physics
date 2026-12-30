"""Propagate inserted mechanical saves on the same thermal clock."""
import argparse
import json

import numpy as np

from .shoe_partner_feedback import _fixed_residuals, _motion, cycle, thermal_bins
from .shoe_partner_interior import _between


def subdivide(capture, count):
    """Interpolate motion only. Use the actual temperature at each inserted save."""
    rows, legs = capture["rows"], capture["legs"]
    if (type(count) is not int or count < 1 or len(rows) != 3 or len(legs) != 2
            or not legs[0]["bins"] or len(legs[0]["bins"]) % count
            or len(legs[0]["bins"]) != len(legs[1]["bins"])):
        raise ValueError("mechanical subdivisions must divide both equal thermal bin counts")
    phases = [0.]
    seeds = [rows[0]]
    rises = [np.zeros(12)]
    stride = len(legs[0]["bins"])//count
    for j, leg in enumerate(legs):
        for k in range(1, count+1):
            phases.append(k/count if not j else 1-k/count)
            seeds.append(_between(rows[j], rows[j+1], k/count))
            rises.append(leg["bins"][k*stride-1]["end_K"])
    return phases, seeds, np.array(rises)


def propagate(base, capture, count=2, iterations=5, *, paths=None):
    if not (base["require_balance"] and base["converged"] and base["projected"]
            and type(iterations) is int and iterations > 0):
        raise ValueError("balanced projected reference and positive iteration budget required")
    phases, seed, initial = subdivide(capture, count)
    bins = base["bins"]//count
    dt = .001/count
    tol = base["tolerance_N"]
    frozen = np.finfo(float).max

    def motion(field, start, tolerance):
        return _motion(phases, field[:, :8], field[:, 8:], start, tolerance,
                       base["reentry"], base["alpha_per_K"])

    def evaluate(rows, field):
        legs = thermal_bins(rows, bins, base["clip_order"], base["share"], True, duration_s=dt)
        updated = np.vstack([field[0], *[leg["bins"][-1]["end_K"] for leg in legs]])
        errors = _fixed_residuals(rows, motion(updated, rows, frozen))
        samples = []
        for j, (r, leg) in enumerate(zip(rows[1:], legs, strict=True), 1):
            resident = r["partner"]["resident"]
            samples.append(dict(time_s=j*dt, iterations=r["iterations"],
                                force_N=r["force_N"], residual_N=r["residual_N"][-1],
                                updated_residual_N=errors[j], points=resident["points"],
                                entries=resident["entries"], entry_cap_N=resident["entry_cap_N"],
                                **leg))
        update = float(abs(updated-field).max())
        report = dict(samples=samples, temperature_update_K=update,
                      updated_residual_N=max(errors), work_J=sum(l["work_J"] for l in legs),
                      shoe_out_J=sum(l["shoe_out_J"] for l in legs),
                      balanced=max(errors) <= tol and update <= base["tolerance_K"])
        return report, updated

    cut = motion(initial, seed, frozen)
    _fixed_residuals(seed, cut)
    split, _ = evaluate(cut, initial)
    # The first repair uses the original temperature history, not heat
    # recomputed on the cut path. Only later passes close the feedback loop.
    field = initial
    rows = cut
    history = []
    for _ in range(iterations):
        rows = motion(field, rows, tol)
        report, field = evaluate(rows, field)
        history.append(report)
        if report["balanced"]:
            break
    if paths is not None:
        paths.update(original=capture["rows"], split=cut, corrected=rows)
    return dict(subdivisions=count, split=split, history=history, converged=history[-1]["balanced"])


def study(reentry="carried", bins=4, count=2, iterations=5, *, paths=None):
    if (type(bins) is not int or type(count) is not int or count < 1 or bins < 1
            or bins % count or type(iterations) is not int or iterations < 1):
        raise ValueError("positive counts and subdivisions dividing bins required")
    capture = {}
    base = cycle(reentry, bins=bins, share=.8723134332533325, clip_order=4,
                 projected=True, require_balance=True, capture=capture)
    result = propagate(base, capture, count, iterations, paths=paths) if base["converged"] else None
    return dict(base=base, refined=result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reentry", choices=["carried", "reset"], default="carried")
    parser.add_argument("--bins", type=int, default=4)
    parser.add_argument("--count", type=int, default=2)
    parser.add_argument("--iterations", type=int, default=5)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
