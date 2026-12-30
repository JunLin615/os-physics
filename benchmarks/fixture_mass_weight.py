"""Pair backward weights with moving-contact error allowances on overlapping pieces."""
import numpy as np
from scipy.sparse.linalg import splu

from .fixture_mass_adjoint import backward


def restrict(values, start, end):
    """Bernstein subdivision onto a subinterval in reverse-time coordinates."""
    if not 0 <= start < end <= 1.:
        raise ValueError("ordered subinterval required")
    sub = np.empty_like(values)
    work = values
    for i in range(values.shape[-1]):
        sub[..., i] = work[..., 0]
        work = (1.-end)*work[..., :-1]+end*work[..., 1:]
    ratio = start/end
    work = sub.copy()
    for i in range(values.shape[-1]):
        sub[..., -1-i] = work[..., -1]
        work = (1.-ratio)*work[..., :-1]+ratio*work[..., 1:]
    return sub


def weigh(op, basis, probe, duration, gate, alpha, beta, tolerance, history, cut, frozen):
    m, k, bulk = (op[name] for name in ("mass", "stiffness", "bulk"))
    trace = op["trace"]
    root = np.linalg.cholesky(trace @ splu(m.tocsc()).solve(trace.T.toarray()))
    contact = np.zeros(2)
    tangent = np.zeros(2)
    stationary = [0.]

    def record(a, b, motion):
        shoe = np.array([trace @ z for z in motion])
        projected = np.array([np.max(np.linalg.norm(np.linalg.solve(root, z), axis=0))
                              for z in shoe])
        if cut is not None:
            total = np.sqrt(np.max(np.sum(motion[0]*(m @ motion[0]), axis=0)))
            stationary[0] += (b-a)*(total*cut["static_residual_sqrtkg_m_s2"]
                                    +projected[0]*cut["force_error_sqrtkg_m_s2"])
        for left, right, force, assembly, _ in history:
            h = min(right, b)-max(left, a)
            if h > 0.:
                x, y = (b-min(right, b))/(b-a), (b-max(left, a))/(b-a)
                clipped = restrict(shoe, x, y) if x < y else shoe
                weights = np.array([np.max(abs(basis @ z), axis=(1, 2)) for z in clipped])
                contact[:] += h*np.sum(weights*force, axis=1)
                tangent[:] += h*projected*assembly

    adj = backward(m, k, bulk, op["stiffness_change"], probe, duration, gate, alpha, beta,
                   tolerance, record)
    start = 0.
    if cut is not None and "equilibrium" in cut:
        load = m @ adj["initial"][0]
        elastic = op["bulk"]+op["pads"]+op.get("horizontal", 0)
        solve = splu((.5*(elastic+elastic.T)).tocsc()).solve
        start = np.sqrt(load @ solve(load))*cut["equilibrium"]["elastic_sqrtJ"][1]
    # Exact moving minus exact frozen has no reconstruction jumps or drift.
    # Its state is dominated by the positive forward comparison, which also
    # charged reconstruction errors. Add the frozen time error separately.
    bound = history[-1][-1]
    defects = (adj["jumps"]+adj["residual"])*bound
    radius = frozen+start+stationary[0]+defects.sum()+contact.sum()+tangent.sum()
    return dict(tolerance=tolerance, steps=adj["steps"], initial_nrad=start, frozen_nrad=frozen,
                stationary_nrad=stationary[0], defects_nrad=defects.tolist(),
                contact_nrad=contact.tolist(), tangent_nrad=tangent.tolist(), radius_nrad=radius)
