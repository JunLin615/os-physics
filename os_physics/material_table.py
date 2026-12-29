"""Convert an inline scalar thermal-property CSV to bounded assembly laws."""
import csv
import io

import numpy as np


def solve(source, csv_text, reference_K, density_kg_m3=None):
    """Fit one affine interval with equally weighted rows, reporting signed residuals."""
    if not isinstance(source, str) or not source.strip() or not isinstance(csv_text, str):
        raise ValueError("provide source and inline csv_text")
    try:
        header, *rows = csv.reader(io.StringIO(csv_text.strip()), strict=True)
    except (ValueError, csv.Error) as error:
        raise ValueError("invalid CSV") from error
    if (len(rows) < 2 or len(set(header)) != len(header)
            or any(len(row) != len(header) for row in rows)):
        raise ValueError("use unique columns and at least two complete rows")
    data = np.asarray(rows, float)
    cols = dict(zip(header, data.T))
    if "T_C" in cols and "T_K" not in cols:
        cols["T_K"] = cols.pop("T_C")+273.15
    if "cp_J_kgK" in cols:
        if (type(density_kg_m3) not in (int, float) or not 0 < density_kg_m3 < np.inf
                or "capacity_J_m3K" in cols):
            raise ValueError("cp_J_kgK requires positive density_kg_m3 and no capacity column")
        cols["capacity_J_m3K"] = cols.pop("cp_J_kgK")*density_kg_m3
    elif density_kg_m3 is not None:
        raise ValueError("only specify density_kg_m3 for cp_J_kgK")
    if set(cols) not in ({"T_K", "conductivity_W_mK"},
                         {"T_K", "conductivity_W_mK", "capacity_J_m3K"}):
        raise ValueError("expected T_K or T_C, conductivity_W_mK and optional heat capacity")
    t = cols.pop("T_K")
    if (not np.isfinite(t).all() or t[0] <= 0 or np.any(np.diff(t) <= 0)
            or type(reference_K) not in (float, int) or not t[0] <= reference_K <= t[-1]):
        raise ValueError("need increasing positive absolute temperatures bracketing reference_K")
    bounds = [float(t[0]), float(t[-1])]
    z = (t-reference_K)/(t[-1]-t[0])
    matrix = np.column_stack((np.ones_like(t), z))
    result = dict(source=source, temperature_K=t.tolist(), density_kg_m3=density_kg_m3,
                  steady={}, storage={}, residual={}, max_relative={})
    for name, values in cols.items():
        if not np.isfinite(values).all() or min(values) <= 0:
            raise ValueError(f"need finite positive {name}")
        a, b = np.linalg.lstsq(matrix, values, rcond=None)[0]
        fit = a+b*z
        slope = b/(t[-1]-t[0])
        if not np.isfinite(fit).all() or min(fit) <= 0 or not np.isfinite(slope):
            raise ValueError(f"nonphysical {name} fit, narrow the table interval")
        thermal = name == "conductivity_W_mK"
        target = result["steady" if thermal else "storage"]
        law, key = (("conductivity_law", "slope_W_mK2") if thermal else
                    ("capacity_law", "slope_J_m3K2"))
        target[name] = [float(a)]
        target[law] = {key: [float(slope)], "range_K": [bounds], "reference_K": [reference_K]}
        result["residual"][name] = (fit-values).tolist()
        result["max_relative"][name] = float(np.max(abs(fit-values)/values))
    return result
