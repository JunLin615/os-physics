"""Cross plane, thickness, bath and gap on a synthetic steady fixture."""
import json
from itertools import product

from .fixture_threshold import Fixture, crossing


def contrasts(values, axes="pzbg"):
    """Anchored mixed differences. Missing vertices invalidate dependent terms."""
    result = {}
    for key in product(range(2), repeat=len(axes)):
        terms = [((-1)**(sum(key)-sum(idx)), values.get(idx))
                 for idx in product(*(range(k+1) for k in key))]
        name = "".join(a for a, k in zip(axes, key) if k) or "base"
        result[name] = (sum(sign*v for sign, v in terms)
                        if all(v is not None for _, v in terms) else None)
    return result


def study(planes=(1, 2), layers=(2, 4), baths=(299.015, 299.025),
          gaps=(17.19, 17.23), top=300.1, limit=20., bounds=(300.09, 300.11)):
    axes = planes, layers, baths, gaps
    if any(len(v) != 2 or not v[0] < v[1] for v in axes):
        raise ValueError("two increasing values per axis required")
    rows, tilt, threshold = [], {}, {}
    for i, j in product(range(2), repeat=2):
        fixture = Fixture(planes[i], layers[j], 12)
        for b, g in product(range(2), repeat=2):
            key = i, j, b, g
            args = dict(bath_K=baths[b], gap_nm=gaps[g])
            row = crossing(fixture, limit, bounds, **args)
            rows.append(dict(row, plane=planes[i], layers=layers[j]))
            if "crossing_K" in row:
                threshold[key] = row["crossing_K"]
            try:
                state = fixture.solve(**args, top_K=top, curve_order=12)
                tilt[key] = state["tilt_rad"]*1e9
                rows[-1].update(tilt_nrad=tilt[key], balance_W=state["balance_W"])
            except ArithmeticError as exc:
                rows[-1]["fixed_top_failure"] = str(exc)
    return dict(top_K=top, bounds_K=bounds, rows=rows, tilt_nrad=contrasts(tilt),
                crossing_K=contrasts(threshold))


if __name__ == "__main__":
    print(json.dumps(study(), allow_nan=False))
