"""Bound omitted harmonic compliance at a fixed positive fixture tangent."""
import argparse
import json

import numpy as np
from scipy.sparse.linalg import splu

from benchmarks.fixture_sensors import direct, fit, footprints, study


def _action(field, w, alpha, beta):
    """Return an extended precision apply for the stored matrices."""
    # Reapply the stored real matrices separately. This also catches rounding
    # during sparse pencil assembly and during projection into the reduced basis.
    mass, bulk, tangent = (field[k+"_free"] for k in ("mass", "bulk", "tangent"))
    w, alpha, beta = map(np.longdouble, (w, alpha, beta))
    def apply(x, transpose=False):
        m, b, k = (a.T if transpose else a for a in (mass, bulk, tangent))
        mx = m@x
        return k@x-w*w*mx+1j*w*(alpha*mx+beta*(b@x))

    return apply


def refine(field, loads, reference, w, alpha, beta, iterations):
    """Use a double LU preconditioner, accumulating corrections in long double."""
    apply = _action(field, w, alpha, beta)
    mass, bulk, tangent = (field[k+"_free"] for k in ("mass", "bulk", "tangent"))
    pencil = tangent-w**2*mass+1j*w*(alpha*mass+beta*bulk)
    factor = splu(pencil.tocsc())
    u = np.array(reference, dtype=np.clongdouble, copy=True)
    rows = []
    for step in range(iterations+1):
        residual = loads[:, 0]-apply(u)
        rows.append(dict(step=step, residual_N=float(np.linalg.norm(residual)),
                         change_m_N=abs(loads.T@(u-reference)).astype(float).tolist()))
        if step < iterations:
            u += factor.solve(residual.astype(complex))
    return u, rows


def discrepancy(field, loads, q, reference, w, alpha, beta):
    """Separate a measured output difference using extended residual evaluation."""
    apply = _action(field, w, alpha, beta)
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


def _norm(metric, residual):
    squares = sum((part*metric.solve(part.astype(float))).sum(axis=0)
                  for part in (residual.real, residual.imag))
    if not np.all(np.isfinite(squares) & (squares >= 0)):
        raise ValueError("invalid dual norm")
    return np.sqrt(squares)


def reapplied(field, loads, q, w, alpha, beta, metric):
    """Reconstruct primal and transposed residuals from stored displacements."""
    apply = _action(field, w, alpha, beta)
    z = np.asarray(q, np.clongdouble)
    primal = loads[:, 0]-apply(z[:, 0])
    dual = loads-apply(z, True)
    try:
        product = np.hypot(1., w/alpha)*_norm(metric, primal)*_norm(metric, dual)
    except ValueError as exc:
        return dict(unresolved=str(exc))
    centre = z.T@primal
    return dict(mantissa_bits=int(np.finfo(np.longdouble).nmant+1),
                real_m_N=centre.real.astype(float).tolist(),
                imag_m_N=centre.imag.astype(float).tolist(),
                remainder_m_N=product.astype(float).tolist(),
                radius_m_N=(abs(centre)+product).astype(float).tolist())


def estimate(field, loads, count, hz, alpha, beta, enrich=0, *, reference=None, refined=None):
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
    details["reapplied"] = reapplied(field, loads, q, w, alpha, beta, metric)
    if refined is not None:
        balance = discrepancy(field, loads, q, refined, w, alpha, beta)
        audit = details["reapplied"]
        if "unresolved" not in audit:
            delta = balance["difference"]
            corrected = np.hypot(np.subtract(delta["real"], audit["real_m_N"]),
                                 np.subtract(delta["imag"], audit["imag_m_N"]))
            audit.update(refined_after_correction_m_N=corrected.tolist(),
                         outside_remainder=np.flatnonzero(
                             np.greater(corrected, audit["remainder_m_N"])).tolist(),
                         outside_radius=np.flatnonzero(
                             np.greater(delta["magnitude"], audit["radius_m_N"])).tolist())
        details.update(refined_balance_m_N=balance, refined_outside_radius=np.flatnonzero(
            np.greater(balance["difference"]["magnitude"], radius)).tolist())
    return dict(**details, dimension=v.shape[1], real_m_N=response.real.tolist(), imag_m_N=response.imag.tolist(),
                radius_m_N=radius.tolist(), orthogonality_m_N=abs(correction).tolist())


def check(factor=1, counts=(6, 12), frequencies=(10000., 20000.), alpha=635.18, beta=1.02558e-6,
          enrich=0, iterations=0):
    if type(iterations) is not int or iterations < 0:
        raise ValueError("nonnegative iteration count required")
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
    if iterations:
        ref["refinements"] = []
    for i, hz in enumerate(frequencies):
        refined = None
        if iterations and "unresolved" not in ref:
            try:
                refined, history = refine(field, loads, solutions[i], 2*np.pi*hz, alpha, beta, iterations)
                ref["refinements"].append(dict(frequency_Hz=hz, history=history))
            except RuntimeError as exc:
                ref["refinements"].append(dict(frequency_Hz=hz, unresolved=str(exc)))
        for k in counts:
            row = estimate(field, loads, k, hz, alpha, beta, enrich,
                           reference=None if "unresolved" in ref else solutions[i], refined=refined)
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
    p.add_argument("--iterations", type=int, default=0)
    p.add_argument("--counts", type=int, nargs="+", default=[6, 12])
    p.add_argument("--frequencies", type=float, nargs="+", default=[10000., 20000.])
    print(json.dumps(check(**vars(p.parse_args())), allow_nan=False))
