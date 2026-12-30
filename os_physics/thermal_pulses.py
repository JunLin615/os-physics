"""Dense linear heat conduction under localized, instantaneous energy inputs."""
import numpy as np
from scipy.linalg import eigh


def _array(data, shape, label):
    values = np.asarray(data)
    if (values.shape != shape or values.dtype.kind not in "fiu"
            or not np.isfinite(values).all()):
        raise ValueError(f"expected finite real {label} of shape {shape}")
    return values.astype(float)


def _symmetric(data, n, label):
    a = _array(data, (n, n), label)
    if not np.allclose(a, a.T, rtol=0., atol=32*np.finfo(float).eps*np.max(abs(a))):
        raise ValueError(f"{label} must be symmetric")
    return .5*a+.5*a.T


def advance(capacity_J_K, conductance_W_K, initial_rise_K, duration_s,
            offsets_s, impulses_J):
    """Return final rise, time integral of rise, and nodal heat defects.

    Offsets are relative to the start of this constant-operator segment.
    The end includes impulses at duration_s. Each impulse is counted once.
    """
    return _evolve(capacity_J_K, conductance_W_K, initial_rise_K, duration_s,
                   offsets_s, impulses_J)[0]


def _uncertainty(C, U, rates, age, weights, phi, offsets, support, previous):
    """Deviations from instantaneous-centroid history under fixed pulse energies."""
    def transfer(kernel):
        transition = (U*kernel) @ U.T @ C
        return (np.maximum(transition, 0.) @ previous+
                np.minimum(transition, 0.) @ previous[:, ::-1])
    final = transfer(np.exp(-age[0]*rates))
    integral = transfer(age[0]*phi[0])
    if support is not None and len(offsets):
        lo, hi = support.T
        if np.any((lo < 0) | (lo > offsets) | (offsets > hi) | (hi > age[0, 0])):
            raise ValueError("each pulse support must contain its mean within the segment")
        # Each modal decay is convex in deposition time. At fixed mean
        # its expectation lies between the mean value and the endpoint
        # mixture. The integrated decay has the opposite defect / rate.
        total = hi-lo
        late = np.divide(offsets-lo, total, out=np.zeros_like(lo), where=total > 0)
        left = np.exp(-(age[0, 0]-lo[:, None])*rates)
        right = np.exp(-(age[0, 0]-hi[:, None])*rates)
        gap = left+late[:, None]*(right-left)-np.exp(-age[1:]*rates)
        # For small arguments subtract the common tangent analytically.
        # exp(x)-1-x = x² phi_2(x), retaining very slow modes.
        from scipy.special import hyp1f1
        small = abs(total[:, None]*rates) < .5
        i, j = np.nonzero(small)
        x, y = (lo[i]-offsets[i])*rates[j], (hi[i]-offsets[i])*rates[j]
        gap[i, j] = .5*np.exp(-age[i+1, 0]*rates[j])*(
            (1-late[i])*x*x*hyp1f1(1., 3., x)+late[i]*y*y*hyp1f1(1., 3., y))
        delta = weights[1:]*np.maximum(gap, 0.)
        for result, changes in ((final, delta), (integral, np.divide(
                -delta, rates, out=np.zeros_like(delta), where=rates != 0))):
            neg = np.minimum(changes, 0.).sum(axis=0)
            pos = np.maximum(changes, 0.).sum(axis=0)
            bounds = np.column_stack((neg, pos))
            result += np.maximum(U, 0.) @ bounds+np.minimum(U, 0.) @ bounds[:, ::-1]
    return final, integral


def _evolve(capacity_J_K, conductance_W_K, initial_rise_K, duration_s,
            offsets_s, impulses_J, support_s=None, previous=None):
    n = len(initial_rise_K)
    if not n:
        raise ValueError("empty thermal system")
    C = _symmetric(capacity_J_K, n, "capacity")
    K = _symmetric(conductance_W_K, n, "conductance")
    start = _array(initial_rise_K, (n,), "rise")
    dt = float(_array(duration_s, (), "duration"))
    t = _array(offsets_s, (len(offsets_s),), "offsets")
    if dt <= 0 or np.any((t < 0) | (t > dt)):
        raise ValueError("positive duration and in-segment pulse offsets required")
    if not len(t) and np.shape(impulses_J) == (0,):
        impulses_J = np.empty((0, n))
    q = _array(impulses_J, (len(t), n), "impulses")
    try:
        rates, U = eigh(K, C)
    except np.linalg.LinAlgError as exc:
        raise ValueError("check positive definite capacity and matrix conditioning") from exc
    if rates[0] < -64*n*np.finfo(float).eps*np.max(abs(rates)):
        raise ValueError("negative decay rate: check passive conductance")
    # Propagate the initial state as an equivalent impulse C T(0).
    # Each modal amplitude decays for exactly the remaining time.
    age = np.r_[dt, dt-t][:, None]
    z = -age*rates
    weights = np.vstack((start @ C, q)) @ U
    phi = np.divide(np.expm1(z), z, out=np.ones_like(z), where=z != 0)
    end = U @ (weights*np.exp(z)).sum(axis=0)
    integral = U @ (weights*age*phi).sum(axis=0)
    defect = C @ (end-start)+K @ integral-q.sum(axis=0)
    if not np.isfinite([end, integral, defect]).all():
        raise ArithmeticError("nonfinite pulse evolution")
    if support_s is not None:
        if not len(t) and np.shape(support_s) == (0,):
            support_s = np.empty((0, 2))
        support_s = _array(support_s, (len(t), 2), "pulse time supports")
        if previous is None:
            previous = np.zeros((n, 2))
    bounds = None if previous is None else _uncertainty(
        C, U, rates, age, weights, phi, t, support_s, previous)
    return (end, integral, defect), bounds


def solve(*, capacity_J_K, initial_rise_K, segments):
    """Evolve signed rises above a fixed datum, with piecewise constant K."""
    if not segments:
        raise ValueError("at least one thermal segment required")
    state = initial_rise_K
    history = []
    previous = None
    for segment in segments:
        values, ranges = _evolve(capacity_J_K, initial_rise_K=state, previous=previous, **segment)
        state, integral, defect = values
        history.append(dict(end_rise_K=state.tolist(), integral_K_s=integral.tolist(),
                            balance_error_J=defect.tolist()))
        if ranges is not None:
            previous, exposure = ranges
            history[-1].update(end_range_K=(state[:, None]+previous).tolist(),
                               integral_range_K_s=(integral[:, None]+exposure).tolist())
    return dict(history=history)
