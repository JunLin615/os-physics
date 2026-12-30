"""Bound omitted harmonic compliance at a fixed positive fixture tangent."""
import argparse
import json

import numpy as np
from scipy.sparse.linalg import splu

from benchmarks.fixture_sensors import direct, fit, footprints, study


def discrepancy(field, loads, q, reference, w, alpha, beta):
    """Separate a measured output difference using extended residual evaluation."""
    # Reapply the stored real matrices separately. This also catches rounding
    # during sparse pencil assembly and during projection into the reduced basis.
    mass, bulk, tangent = (field[k+"_free"] for k in ("mass", "bulk", "tangent"))
    w, alpha, beta = map(np.longdouble, (w, alpha, beta))
    def apply(x, transpose=False):
        m, b, k = (a.T if transpose else a for a in (mass, bulk, tangent))
        mx = m@x
        return k@x-w*w*mx+1j*w*(alpha*mx+beta*(b@x))

    z, u = np.asarray(q, np.clongdouble), np.asarray(reference, np.clongdouble)
    d = u-z[:, 0]
    direct_residual = loads[:, 0]-apply(u)
    reduced_residual = loads[:, 0]-apply(z[:, 0])
    dual_residual = loads-apply(z, True)
    reduced_part = z.T@reduced_residual
    direct_part = -z.T@direct_residual
    remainder = dual_residual.T@d
    difference = loads.T@d
    closure = difference-reduced_part-direct_part-remainder

    def pack(value):
        return dict(real=value.real.astype(float).tolist(), imag=value.imag.astype(float).tolist(),
                    magnitude=np.abs(value).astype(float).tolist())
    return dict(mantissa_bits=int(np.finfo(np.longdouble).nmant+1),
                difference=pack(difference), reduced=pack(reduced_part),
                direct=pack(direct_part), dual=pack(remainder), closure=pack(closure))


def estimate(field, loads, count, hz, alpha, beta, enrich=0, *, reference=None):
    """Real load columns in free coordinates. Bound complex errors in exact arithmetic."""
    if not (0 < hz < np.inf and 0 < alpha < np.inf and 0 <= beta < np.inf
            and 1 <= count <= field["vectors"].shape[1]):
        raise ValueError("require positive frequency, mass loss and count, nonnegative bulk loss")
    if type(enrich) is not int or enrich < 0:
        raise ValueError("require nonnegative enrichment count")
    w = 2*np.pi*hz
    mass, bulk, tangent = (field[k+"_free"] for k in ("mass", "bulk", "tangent"))
    v = field["vectors"][field["free"], :count]
    try:
        if enrich:
            static = splu(tangent.tocsc())
            v = np.linalg.qr(v, mode="reduced")[0]
        for step in range(enrich+1):
            av = tangent@v-w*w*(mass@v)+1j*w*(alpha*(mass@v)+beta*(bulk@v))
            coefficients = np.linalg.solve(v.T@av, v.T@loads)
            q = v@coefficients
            residual = loads-av@coefficients
            if step == enrich or v.shape[1] == v.shape[0]:
                break
            # Real subspace shared by all sources and receivers at this frequency.
            extra = static.solve(np.column_stack((residual.real, residual.imag)))
            original = np.linalg.norm(extra)
            for _ in range(2):
                extra -= v@(v.T@extra)
            u, singular, _ = np.linalg.svd(extra, full_matrices=False)
            keep = singular > np.finfo(float).eps*max(extra.shape)*original
            if not np.any(keep):
                break
            v = np.column_stack((v, u[:, keep]))
        gamma = w/alpha
        metric = splu((tangent+(gamma*w*beta)*bulk).tocsc())
    except (np.linalg.LinAlgError, RuntimeError) as exc:
        return dict(unresolved=str(exc))
    squares = sum((part*metric.solve(part)).sum(axis=0)
                  for part in (residual.real, residual.imag))
    if not np.all(np.isfinite(squares) & (squares >= 0)):
        return dict(unresolved="invalid dual norm")
    # Correct for roundoff in Galerkin orthogonality using the transpose,
    # not the adjoint, of the approximate receiver response.
    correction = q.T@residual[:, 0]
    response = loads.T@q[:, 0]
    radius = abs(correction)+np.hypot(1., gamma)*np.sqrt(squares[0])*np.sqrt(squares)
    details = {} if reference is None else dict(
        balance_m_N=discrepancy(field, loads, q, reference, w, alpha, beta))
    return dict(**details, dimension=v.shape[1], real_m_N=response.real.tolist(), imag_m_N=response.imag.tolist(),
                radius_m_N=radius.tolist(), orthogonality_m_N=abs(correction).tolist())


def check(factor=1, counts=(6, 12), frequencies=(10000., 20000.), alpha=635.18, beta=1.02558e-6, enrich=0):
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
    solutions = []
    ref = direct(field, None, frequencies, alpha, beta, footprints_z=weights, solutions=solutions)
    rows = []
    for i, hz in enumerate(frequencies):
        for k in counts:
            row = estimate(field, loads, k, hz, alpha, beta, enrich,
                           reference=None if "unresolved" in ref else solutions[i])
            if "unresolved" not in row and "unresolved" not in ref:
                row["direct_difference_m_N"] = np.hypot(*(
                    np.subtract(row[key], ref[key][i]) for key in ("real_m_N", "imag_m_N"))).tolist()
                row["direct_outside_radius"] = np.flatnonzero(
                    np.greater(row["direct_difference_m_N"], row["radius_m_N"])).tolist()
            rows.append(dict(row, frequency_Hz=hz, count=k))
    return dict(factor=factor, enrich=enrich, boxes_m=boxes, alpha_per_s=alpha, beta_s=beta,
                direct=ref, frequency_Hz=list(frequencies), rows=rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--factor", type=int, default=1)
    p.add_argument("--enrich", type=int, default=0)
    p.add_argument("--counts", type=int, nargs="+", default=[6, 12])
    p.add_argument("--frequencies", type=float, nargs="+", default=[10000., 20000.])
    print(json.dumps(check(**vars(p.parse_args())), allow_nan=False))
