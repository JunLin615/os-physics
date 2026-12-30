"""Refine a physical shared-clock trial, keeping a single material corner."""
from fractions import Fraction as Q
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

from benchmarks.fin_clock_cover import feasible
from benchmarks.fin_clock_domain import Filter
from benchmarks.fin_clock_material import FIELDS
from benchmarks.fin_clock_trial import material
from os_physics import solve


def refine(filters, targets, start, steps=3):
    """Joint local minimax proposal in µK. No box exclusions."""
    point = np.array(start, dtype=float)
    if point.shape != (11,) or not np.isfinite(point).all() or not np.array_equal(
            feasible(point[8:]), point[8:]):
        raise ValueError("supply two complex drives, four offsets and one admissible clock")
    if type(steps) is not int or steps < 1:
        raise ValueError("positive iteration count required")
    if len(filters) != 2 or len(targets) != 2 or any(
            len(row) != 2 for row in (*filters, *targets)):
        raise ValueError("two runs of two channels required")
    costs = []
    best = None
    for step in range(steps+1):
        rows, errors = [], []
        for i, pair in enumerate(filters):
            a, b, u, v = point[4*i:4*i+4]
            for j, (ch, offset) in enumerate(zip(pair, (u, v), strict=True)):
                z, jac = ch.evaluate(point[8:], np.zeros(3))[:2]
                target = np.asarray(targets[i][j], dtype=float)
                if target.shape != z.shape or not np.isfinite(target).all():
                    raise ValueError("one finite target per filter window required")
                drive = complex(a, b)  # relative to 0.5 mW
                errors.extend((drive*z).real+offset-target)
                row = np.zeros((len(z), 11))
                row[:, 4*i:4*i+2] = np.column_stack([z.real, -z.imag])
                row[:, 4*i+2+j] = 1
                row[:, 8:] = (drive*jac).real
                rows.extend(row)
        costs.append(float(max(map(abs, errors))))
        if costs[-1] == min(costs):
            best = point.copy()
        if step == steps:
            break
        matrix = np.asarray(rows)
        limits = np.array([[.10, .14], [0, 40], [-.5, .5]])-point[8:, None]
        opt = linprog([0.]*11+[1.], np.column_stack([np.vstack([matrix, -matrix]),
                                                    -np.ones(2*len(rows))]),
                      np.r_[-np.array(errors), errors],
                      bounds=[(None, None)]*8+limits.tolist()+[(0, None)],
                      options={"primal_feasibility_tolerance": 1e-10,
                               "dual_feasibility_tolerance": 1e-10})
        if not opt.success:
            raise ArithmeticError(opt.message)
        point += opt.x[:-1]
        point[8:] = feasible(point[8:])
    return best, costs


def proposal(ppm):
    root = Path(__file__).parents[1]
    model = json.loads((root/"examples/fin_channels.json").read_text())
    seed = json.loads((root/"benchmarks/data/fin_clock_witness.json").read_text())
    rod = model["loaded_cover"]["rod"]
    relative = Q(ppm)/10**6
    if not 0 <= relative < 1:
        raise ValueError("nonnegative relative radius below one required")
    coefficients = material(rod, relative, [0, 0, 1, 0, 0, 0, 0, 0], FIELDS)
    runs = model["runs"]

    def ports(params):
        response = solve(dict(params, kind="fin_impedance",
                              frequency_Hz=[run["frequency_Hz"] for run in runs]))
        return (np.array(response["real_K_W"])+1j*np.array(response["imag_K_W"]))[:, 2:, 0]

    target = ports(rod)
    trial = ports(dict(rod, **coefficients))
    filters, targets, start = [], [], []
    for i, (run, clock, settings) in enumerate(zip(
            runs, ((.11, 0., 0.), (.13, 40., 0.)), seed["runs"], strict=True)):
        filters.append([Filter(run, i, j, trial[i, j]) for j in (1, 0)])
        targets.append([Filter(run, i, j, target[i, j]).evaluate(clock, np.zeros(3))[0].real
                        for j in (1, 0)])
        start.extend(2*x for x in settings["drive_mW"])
        start.extend(settings["offsets_uK"])
    best, costs = refine(filters, targets, start+seed["clock"])
    fitted = [dict(drive_mW=(best[i:i+2]/2).tolist(), offsets_uK=best[i+2:i+4].tolist())
              for i in (0, 4)]
    return dict(ppm=ppm, coefficients=coefficients, clock=best[8:].tolist(), runs=fitted), costs


if __name__ == "__main__":
    import sys
    case, costs = proposal(sys.argv[1])
    print(json.dumps(dict(case=case, costs_uK=costs), allow_nan=False))
