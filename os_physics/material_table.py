"""Convert an inline scalar thermal-property CSV to bounded assembly laws."""
import csv
import io

import numpy as np


def _mechanics(t, reference, modulus, length, nu):
    if (type(nu) not in (int, float) or not -1 < nu < .5 or len(t) < 3
            or not np.isfinite([modulus, length]).all() or min(modulus) <= 0 or min(length) <= 0):
        raise ValueError("need constant nu, three or more positive E_Pa and length_ratio rows")
    span = t[-1]-t[0]
    z = (t-reference)/span
    matrix = np.column_stack((np.ones_like(z), z, z*z))
    e, slope = np.linalg.lstsq(matrix[:, :2], modulus, rcond=None)[0]
    coeff, _, rank, _ = np.linalg.lstsq(matrix, length, rcond=None)
    base, linear, quadratic = coeff
    fitted = matrix @ coeff
    young = e+slope*z
    minimum = min(fitted)
    if quadratic > 0:
        vertex = np.clip(-linear/(2*quadratic), z[0], z[-1])
        minimum = base+vertex*(linear+vertex*quadratic)
    if rank != 3 or minimum <= 0 or min(young) <= 0 or not np.isfinite([young, fitted]).all():
        raise ValueError("unresolved or nonpositive mechanical fit, narrow the interval")
    limits = [float(t[0]-reference), float(t[-1]-reference)]
    material = dict(E_Pa=float(e), nu=nu, alpha_per_K=float(linear/(span*base)),
                    stiffness_law=dict(slope_per_K=float(slope/(span*e)), range_delta_K=limits),
                    alpha_law=dict(slope_per_K2=float(2*quadratic/(span**2*base)), range_delta_K=limits))
    return dict(material=material, reference_K=reference, fitted_reference_length_ratio=float(base),
                residual_E_Pa=(young-modulus).tolist(), residual_length_ratio=(fitted-length).tolist())


def _columns(source, csv_text):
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
    return cols


def solve(source, csv_text, reference_K, density_kg_m3=None, nu=None):
    """Fit one affine interval with equally weighted rows, reporting signed residuals."""
    cols = _columns(source, csv_text)
    if "cp_J_kgK" in cols:
        if (type(density_kg_m3) not in (int, float) or not 0 < density_kg_m3 < np.inf
                or "capacity_J_m3K" in cols):
            raise ValueError("cp_J_kgK requires positive density_kg_m3 and no capacity column")
        cols["capacity_J_m3K"] = cols.pop("cp_J_kgK")*density_kg_m3
    elif density_kg_m3 is not None:
        raise ValueError("only specify density_kg_m3 for cp_J_kgK")
    modulus, length = cols.pop("E_Pa", None), cols.pop("length_ratio", None)
    if any(v is not None for v in (modulus,length,nu)) and any(v is None for v in (modulus,length,nu)):
        raise ValueError("supply E_Pa, length_ratio and nu together")
    supported = [{"T_K", "conductivity_W_mK"}, {"T_K", "conductivity_W_mK", "capacity_J_m3K"}]
    if modulus is not None:
        supported.append({"T_K"})
    if set(cols) not in supported:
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
    if modulus is not None:
        result["mechanics"] = _mechanics(t, reference_K, modulus, length, nu)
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
