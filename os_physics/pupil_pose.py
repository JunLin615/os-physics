"""Transport a mechanical face pose into an unfolded optical chart."""
import numpy as np


def _basis(frame):
    u, v = (np.asarray(frame[k], float) for k in ("u", "v"))
    if u.shape != (3,) or v.shape != (3,):
        raise ValueError("need two three-dimensional axes")
    basis = np.column_stack((u, v, np.cross(u, v)))
    if not np.allclose(basis.T @ basis, np.eye(3), atol=1e-10, rtol=0):
        raise ValueError("need orthonormal chart axes")
    return basis


def solve(*, frame, origin_m, u, v, rotation, translation_m):
    """Map the same material pixel and its basis, with no displacement phase."""
    mechanical = _basis(dict(u=u, v=v))
    optical = _basis(frame)
    r = np.asarray(rotation, float)
    if (r.shape != (3, 3) or not np.allclose(r.T @ r, np.eye(3), atol=1e-10, rtol=0)
            or np.linalg.det(r) <= 0):
        raise ValueError("need a proper rigid rotation")
    p, t, start = (np.asarray(x, float) for x in (origin_m, translation_m, frame["origin_nm"]))
    if any(x.shape != (3,) or not np.isfinite(x).all() for x in (p, t, start)):
        raise ValueError("check chart origins and translation")
    # Cold mechanical and unfolded optical charts share the first pixel.
    unfold = optical @ mechanical.T
    delta = unfold @ ((r - np.eye(3)) @ p + t)
    moved = unfold @ r @ mechanical
    return dict(frame=dict(origin_nm=(start + delta*1e9).tolist(),
                           u=moved[:, 0].tolist(), v=moved[:, 1].tolist()),
                shift_m=delta.tolist(), unfold=unfold.tolist())
