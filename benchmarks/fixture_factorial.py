"""Joint modulus, bath and reseating contrasts on the steady fixture."""
from itertools import product
import json

import numpy as np

from .fixture_hex import Fixture
from .fixture_patch import summarize


FACTORS = ("modulus", "bath", "rest")
SIGNS = list(product((-1, 1), repeat=3))


def coefficients(rows):
    """Hadamard half-effects of the eight corners, in output units."""
    table = {tuple(row["signs"]): row.get("tilt_nrad") for row in rows}
    if len(rows)!=8 or set(table)!=set(SIGNS) or any(v is None for v in table.values()):
        return None
    y = np.array([table[k] for k in SIGNS])
    if not np.isfinite(y).all():
        raise ValueError("finite signed tilts required")
    terms = {}
    for i in range(8):
        axes = [j for j in range(3) if i & (1<<j)]
        name = "_".join(FACTORS[j] for j in axes) or "mean"
        terms[name] = float(y @ np.prod(np.array(SIGNS)[:, axes], axis=1)/8)
    return terms


def study(method, plane=1, layers=2):
    if method not in ("brick","tetrahedron"):
        raise ValueError("choose brick or tetrahedron")
    rows = []
    bricks = {}
    for e, b, d in SIGNS:
        modulus = 70.+3.5*e
        options = dict(bath_K=299.02+.005*b, gap_nm=17.21, rest_nm=[0., .01*d, 0.])
        row = dict(signs=[e,b,d], modulus_GPa=modulus, **options)
        try:
            if method=="brick":
                if e not in bricks:
                    bricks[e] = Fixture(plane, layers, 12, modulus_GPa=modulus)
                r = bricks[e].solve(**options, curve_order=12)
            else:
                r = summarize(plane=plane, layers=layers, depth=2, modulus_GPa=modulus, **options)
            row.update(tilt_nrad=r["tilt_rad"]*1e9, compression_N=r["compression_N"],
                       total_W=r["total_W"])
        except (ArithmeticError, RuntimeError, ValueError) as exc:
            row["unresolved"] = str(exc)
        rows.append(row)
    return dict(method=method, plane=plane, layers=layers, rows=rows,
                coefficients_nrad=coefficients(rows))


if __name__ == "__main__":
    for method in ("brick", "tetrahedron"):
        print(json.dumps(study(method), allow_nan=False), flush=True)
