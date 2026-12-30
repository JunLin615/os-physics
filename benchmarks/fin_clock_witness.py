"""Bound a physical shared-rod candidate against ideal split-clock readings."""
from fractions import Fraction as Q
import json
from pathlib import Path

import numpy as np

from benchmarks.fin_clock_cover import feasible
from benchmarks.fin_clock_jacobian import Check, _product, _value
from benchmarks.fin_clock_lp import _round
from benchmarks.fin_clock_material import FIELDS
from benchmarks.fin_clock_space import _sqrt, audited_ports


def _modulus(z):
    return _sqrt(sum(v*v for v in z))


def _reading(transfer, error, port, radius, drive_mW, offset):
    """Transfer contains 500 times the dimensionless unit filter response."""
    v, z = _value(transfer), _value(port)
    d = tuple(2*Q(a) for a in drive_mW)
    r = Q(radius)
    centre = _product(_product(d, z), v)[0]+Q(offset)
    spread = _modulus(d)*((_modulus(z)+r)*Q(error)+r*_modulus(v))
    return centre, spread


def _validate(rod, case):
    relative = Q(case["ppm"])/10**6
    changed = case["coefficients"]
    if not 0 <= relative < 1 or set(changed) != set(FIELDS):
        raise ValueError("use three rod coefficients and a relative radius in [0,1)")
    for name in FIELDS:
        if abs(Q(changed[name])/Q(rod[name])-1) > relative:
            raise ValueError("material outside the proposed range")
    if not np.array_equal(feasible(case["clock"]), case["clock"]):
        raise ValueError("timing point outside the shared clock box")
    return dict(rod, **changed)


def check(case):
    """One timing triple and rod for both frequencies and every observation."""
    model = json.loads((Path(__file__).parents[1]/"examples/fin_channels.json").read_text())
    rod = model["loaded_cover"]["rod"]
    changed = _validate(rod, case)
    rows = []
    lower = upper = Q()
    for i, (run, settings, clock) in enumerate(zip(
            model["runs"], case["runs"], ((.11, 0., 0.), (.13, 40., 0.)), strict=True)):
        f = run["frequency_Hz"]
        nominal, nr = audited_ports(rod, f, 12)
        trial, tr = audited_ports(changed, f, 12)
        for j, offset in zip((1, 0), settings["offsets_uK"], strict=True):
            response = Check(run, i, j, 1.)

            def signals(point):
                values = response.filt.evaluate(point, np.zeros(3))[0]
                return zip(values, response.errors(point)[:, 0], strict=True)

            intervals = []
            for (x, dx), (y, dy) in zip(signals(clock), signals(case["clock"]), strict=True):
                ref, dr = _reading(x, dx, nominal[j], nr[j], (.5, 0.), 0.)
                fit, df = _reading(y, dy, trial[j], tr[j], settings["drive_mW"], offset)
                centre, spread = fit-ref, df+dr
                intervals.append([_round(centre-spread, -1), _round(centre+spread, 1)])
                lower = max(lower, abs(centre)-spread)
                upper = max(upper, abs(centre)+spread)
            rows.append(dict(frequency_Hz=f, channel="span" if j else "bead", errors_uK=intervals))
    return dict(ppm=case["ppm"], max_abs_uK=[_round(lower, -1), _round(upper, 1)],
                within_1uK=upper <= 1, channels=rows)


if __name__ == "__main__":
    path = Path(__file__).parent/"data/fin_clock_witness.json"
    print(json.dumps(check(json.loads(path.read_text())), allow_nan=False))
