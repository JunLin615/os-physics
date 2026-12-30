"""Bound omitted harmonic compliance at a fixed positive fixture tangent."""
import argparse
import json

import numpy as np
from scipy.sparse.linalg import splu

from benchmarks.fixture_sensors import direct, fit, footprints, study


def estimate(field, loads, count, hz, alpha, beta):
    """Real load columns in free coordinates. Bound complex errors in exact arithmetic."""
    if not (0 < hz < np.inf and 0 < alpha < np.inf and 0 <= beta < np.inf
            and 1 <= count <= field["vectors"].shape[1]):
        raise ValueError("require positive frequency, mass loss and count, nonnegative bulk loss")
    w = 2*np.pi*hz
    mass, bulk, tangent = (field[k+"_free"] for k in ("mass", "bulk", "tangent"))
    v = field["vectors"][field["free"], :count]
    av = tangent@v-w*w*(mass@v)+1j*w*(alpha*(mass@v)+beta*(bulk@v))
    try:
        coefficients = np.linalg.solve(v.T@av, v.T@loads)
        gamma = w/alpha
        metric = splu((tangent+(gamma*w*beta)*bulk).tocsc())
    except (np.linalg.LinAlgError, RuntimeError) as exc:
        return dict(unresolved=str(exc))
    q = v@coefficients
    residual = loads-av@coefficients
    squares = sum((part*metric.solve(part)).sum(axis=0)
                  for part in (residual.real, residual.imag))
    if not np.all(np.isfinite(squares) & (squares >= 0)):
        return dict(unresolved="invalid dual norm")
    # Correct for roundoff in Galerkin orthogonality using the transpose,
    # not the adjoint, of the approximate receiver response.
    correction = q.T@residual[:, 0]
    response = loads.T@q[:, 0]
    radius = abs(correction)+np.hypot(1., gamma)*np.sqrt(squares[0])*np.sqrt(squares)
    return dict(real_m_N=response.real.tolist(), imag_m_N=response.imag.tolist(),
                radius_m_N=radius.tolist(), orthogonality_m_N=abs(correction).tolist())


def check(factor=1, counts=(6, 12), frequencies=(10000., 20000.), alpha=635.18, beta=1.02558e-6):
    run = study("P1", 2, 2, factor, factor, trilinear=True, heater_W=1.e-5,
                include_temperature=True, cut_order=12)
    field = {}
    modes = fit(run, [1, 2], [0., 0.], max(counts), shapes=field)
    if not field:
        return modes
    boxes = [[.018, .020, 0., .004], [.018, .020, .004, .008], [.008, .012, 0., .008]]
    weights = footprints(field, boxes)
    full = np.zeros((len(field["vectors"]), len(boxes)))
    full[2::3] = weights.T
    loads = full[field["free"]]
    ref = direct(field, None, frequencies, alpha, beta, footprints_z=weights)
    rows = []
    for i, hz in enumerate(frequencies):
        for k in counts:
            row = estimate(field, loads, k, hz, alpha, beta)
            if "unresolved" not in row and "unresolved" not in ref:
                row["direct_difference_m_N"] = np.hypot(*(
                    np.subtract(row[key], ref[key][i]) for key in ("real_m_N", "imag_m_N"))).tolist()
            rows.append(dict(row, frequency_Hz=hz, count=k))
    return dict(factor=factor, boxes_m=boxes, alpha_per_s=alpha, beta_s=beta,
                direct=ref, frequency_Hz=list(frequencies), rows=rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--factor", type=int, default=1)
    p.add_argument("--counts", type=int, nargs="+", default=[6, 12])
    p.add_argument("--frequencies", type=float, nargs="+", default=[10000., 20000.])
    print(json.dumps(check(**vars(p.parse_args())), allow_nan=False))
