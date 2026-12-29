"""Cross bulk mesh, shoe integration and pressure seeds for a synthetic plate."""
import argparse
import json
from itertools import product

import numpy as np

from .fixture_gradient import brick
from .fixture_joint import contrasts
from .fixture_patch import summarize


def study(planes=(1, 2), layers=(1, 2), starts_Pa=(0., 1000.),
          gap_nm=17.21, bath_K=299.02, modulus_slope_per_K=-.002, method_filter=None):
    """Signed effects at fixed geometry. Missing corners propagate to contrasts."""
    if method_filter not in (None, "Q2", "P2"):
        raise ValueError("choose Q2 or P2")
    for levels in (planes, layers):
        if (len(levels) != 2 or any(type(k) is not int or k <= 0 for k in levels)
                or levels[0] >= levels[1]):
            raise ValueError("two increasing positive counts per mesh axis required")
    if (not starts_Pa or any(type(p) not in (float, int) or not 0 <= p < np.inf
                             for p in starts_Pa)):
        raise ValueError("supply nonnegative finite pressure starts")
    for method, levels in (("Q2", (6, 12)), ("P2", (2, 3))):
        if method_filter is not None and method != method_filter:
            continue
        for pressure in starts_Pa:
            rows, tilt = [], {}
            for key in product(range(2), repeat=3):
                i, j, k = key
                opts = dict(plane=planes[i], layers=layers[j], gap_nm=gap_nm,
                            bath_K=bath_K, modulus_slope_per_K=modulus_slope_per_K)
                if method == "Q2":
                    # 1e12 N/m³ penalty. Zero displacement starts fully open.
                    opts.update(curve_order=levels[k],
                                start_nm=-gap_nm-pressure/1000 if pressure else 0.)
                else:
                    opts.update(depth=levels[k], initial_Pa=pressure)
                row = opts.copy()
                try:
                    result = (brick if method == "Q2" else summarize)(**opts)
                    row.update(result)
                    tilt[key] = result["tilt_rad"]*1e9
                except (ArithmeticError, ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
                    row["unresolved"] = str(exc)
                rows.append(row)
            yield dict(method=method, start_Pa=pressure, rows=rows,
                       effects_nrad=contrasts(tilt, "pzc"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--method", choices=("Q2", "P2"))
    for group in study(method_filter=parser.parse_args().method):
        print(json.dumps(group, allow_nan=False), flush=True)
