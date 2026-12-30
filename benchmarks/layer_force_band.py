"""One aperture for direct stress, weak reaction and between-grid changes."""
from fractions import Fraction as Q
import json

from .layer_minimax import study
from .layer_paired_work import fields
from .layer_transverse import channels


def band(records):
    """Minimize all direct/work gaps plus changes relative to the first reaction."""
    if not records:
        raise ValueError("need a reference")
    rows = [(order, matrix, d-w) for order, matrix, d, w, _ in records]
    base = records[0][3]
    rows.extend((order, matrix, w-base) for order, matrix, _, w, _ in records[1:])
    result = study(rows)
    weights = list(map(Q, result["coefficients"]))
    area = Q(.0025)*(Q(.01)-Q(.0075))/9
    result["weighted_area_m2"] = float(area)
    result["observations"] = [
        dict(direct_Pa=float(d @ weights), work_Pa=float(w @ weights),
             clamp_x_N=float(-area*(w @ weights)), interpolation_bound_Pa=float(error))
        for _, _, d, w, error in records]
    return result


if __name__ == "__main__":
    records = []
    for corner, offset in [(False, 0), (True, 0), (True, -10), (True, 10)]:
        records.append(channels(*fields(6, 8, clamp_splits=1, corner=corner,
                                        interface_um=offset)))
        print(json.dumps(dict(refined=corner, interface_um=offset, **band(records)),
                         allow_nan=False), flush=True)
