"""Differential pad seating of a synthetic steady fixture."""
import json

from .fixture_hex import Fixture
from .fixture_patch import summarize


def study(plane=1, layers=2, offset_nm=.01):
    f = Fixture(plane, layers, 12)
    for method in ("brick", "tetrahedron"):
        for d in (-offset_nm, 0., offset_nm):
            options = dict(rest_nm=[0.,d,0.], gap_nm=17.21, bath_K=299.02)
            row = dict(method=method, plane=plane, layers=layers, **options)
            try:
                if method == "brick":
                    r = f.solve(**options, curve_order=12)
                else:
                    r = summarize(plane=plane, layers=layers, depth=2, **options)
                row.update(tilt_nrad=r["tilt_rad"]*1e9, compression_N=r["compression_N"],
                           total_W=r["total_W"])
            except (ArithmeticError, ValueError, RuntimeError) as exc:
                row["unresolved"] = str(exc)
            yield row


if __name__ == "__main__":
    for r in study():
        print(json.dumps(r, allow_nan=False), flush=True)
