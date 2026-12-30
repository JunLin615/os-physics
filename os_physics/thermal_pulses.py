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
    return end, integral, defect


def solve(*, capacity_J_K, initial_rise_K, segments):
    """Evolve signed rises above a fixed datum, with piecewise constant K."""
    if not segments:
        raise ValueError("at least one thermal segment required")
    state = initial_rise_K
    history = []
    for segment in segments:
        state, integral, defect = advance(capacity_J_K, initial_rise_K=state, **segment)
        history.append(dict(end_rise_K=state.tolist(), integral_K_s=integral.tolist(),
                            balance_error_J=defect.tolist()))
    return dict(history=history)
