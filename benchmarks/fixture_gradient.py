"""Local modulus feedback on a synthetic finite plate and cooled shoe."""
import json

import numpy as np

from .fixture_hex import Fixture
from .fixture_patch import summarize


def brick(modulus_slope_per_K, plane=1, layers=2, curve_order=12, max_updates=8,
          thermal_orders=(2, 2, 2), _temperature=False, **settings):
    """Iterate the nodal temperature used only in the elastic tensor."""
    if not -1 < modulus_slope_per_K < 1:
        raise ValueError("modulus must stay positive over 299 to 301 K")
    frozen = None
    for update in range(max_updates+1):
        fixture = Fixture(plane, layers, 12, _frozen=frozen, thermal_orders=thermal_orders)
        result = fixture.solve(curve_order=curve_order, _temperature=True, **settings)
        delta = result.pop("delta_K")
        if not np.all(abs(delta) <= 1.):
            raise ValueError("nodal temperature outside 299 to 301 K")
        if frozen is not None:
            error = float(np.max(abs(delta-frozen[1])))
            if error <= 1e-10:
                if _temperature:
                    result['delta_K'] = delta
                return dict(**result, modulus_slope_per_K=modulus_slope_per_K,
                            curve_order=curve_order, updates=update, mismatch_K=error,
                            temperature_range_K=[300.+delta.min(), 300.+delta.max()])
        frozen = modulus_slope_per_K, delta
    raise ArithmeticError(f"unresolved stiffness after {max_updates} updates")


def compare(layers=2, plane=1, gap_nm=17.21, bath_K=299.02):
    settings = dict(plane=plane, layers=layers, gap_nm=gap_nm, bath_K=bath_K)
    for method, levels in (("brick", (6, 12)), ("tetrahedron", (1, 2, 3))):
        for level in levels:
            for slope in (0., -.002):
                row = dict(method=method, **settings, modulus_slope_per_K=slope)
                try:
                    if method == "brick":
                        row["curve_order"] = level
                        result = brick(slope, curve_order=level, **settings)
                    else:
                        row["depth"] = level
                        result = summarize(modulus_slope_per_K=slope or None,
                                           depth=level, **settings)
                    row.update(result)
                except (ArithmeticError, RuntimeError, ValueError) as exc:
                    row["unresolved"] = str(exc)
                yield row


if __name__ == "__main__":
    for row in compare():
        print(json.dumps(row, allow_nan=False), flush=True)
