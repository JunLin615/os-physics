"""Moving positive region of an affine P1 stop on the reference surface."""
import numpy as np
from scipy.sparse import kron, eye

from ._sparse import factor, matrix
from .contact_heat import _positive


def mass(x, faces, d, also=None):
    """Consistent surface mass restricted to d>0 and optionally also>0."""
    blocks = []
    for face in faces:
        a, b, c = x[face]
        area = np.linalg.norm(np.cross(b-a, c-a))/2
        block = np.zeros((3, 3))
        for tri in _positive(d[face]):
            pieces = [tri] if also is None else (t @ tri for t in _positive(tri @ also[face]))
            for piece in pieces:
                scale = area*abs(np.linalg.det(piece))/12
                block += scale*(piece.T @ (np.eye(3)+1) @ piece)
        blocks.append(block)
    return matrix(faces, blocks, len(x))


def interval(x, stop, a, b):
    faces = np.asarray(stop["faces"])
    n = np.asarray(stop["normal"])/np.linalg.norm(stop["normal"])
    p, q = [np.asarray(s["displacement_m"]) @ n-stop["gap_m"] for s in (a, b)]
    A, B = mass(x, faces, p), mass(x, faces, q)
    overlap = mass(x, faces, p, q)
    estimate = -.5*stop["stiffness_N_m3"]*((A @ p+B @ q) @ (q-p))
    work = a["elastic_energy"]["stop_J"]-b["elastic_energy"]["stop_J"]
    return dict(work_J=work, endpoint_estimate_J=float(estimate),
                endpoint_error_J=float(estimate-work),
                switched_area_m2=max(0., float(A.sum()+B.sum()-2*overlap.sum())))


def equilibrium(stop, x, cells, edges, K, f, u, tangent, hint):
    from ._stops import _samples
    spec = dict(stop)
    if (spec.pop("clip_P1") is not True or edges or "gap_m" not in spec
            or spec.get("subdivisions", 0) != 0):
        raise ValueError("clip_P1 needs a single unilateral linear stop without subdivision")
    _, area, _, [(_, n, k, gap, _)] = _samples([spec], x, cells, edges, len(u))
    faces = np.asarray(spec["faces"])
    projection = kron(eye(len(x)), n[None, :], format="csr")
    base = tangent.T @ K @ tangent
    normal = projection @ tangent
    if base.shape[0]:
        factor(base, hint)
    for iteration in range(1, 65):
        d = projection @ u-gap
        M = mass(x, faces, d)
        load = k*(M @ d)
        elastic = tangent.T @ (K @ u-f)
        grad = elastic+normal.T @ load
        if not grad.size or np.linalg.norm(grad, np.inf) <= 1e-11*max(
                np.linalg.norm(K @ u, np.inf), np.linalg.norm(elastic, np.inf), np.linalg.norm(tangent.T @ f, np.inf)):
            break
        # Pressure vanishes on the moving boundary, so the tangent needs
        # only the mass over the current compressed polygon.
        step = factor(base+k*(normal.T @ M @ normal), hint)(-grad)
        advance = normal @ step
        slope, curve = elastic @ step, step @ (base @ step)
        t = 1.
        for _ in range(60):
            trial = d+t*advance
            delta = t*(slope+.5*t*curve)+.5*k*(trial @ (mass(x, faces, trial) @ trial)-d @ (M @ d))
            if delta <= 1e-4*t*(grad @ step) or abs(delta) < 1e-14*abs(d @ load):
                break
            t *= .5
        else:
            raise ValueError("clip_P1 line search failed")
        u += t*(tangent @ step)
    else:
        raise ValueError("clip_P1 equilibrium did not converge")
    force = -load[:, None]*n
    energy = float(.5*d @ load)
    active = float(M.sum())
    result = dict(unilateral=True, area_m2=float(area.sum()), samples=0, clip_P1=True,
                  active_area_range_m2=[active, active], active_area_m2=active,
                  normal_force_N=float(-load.sum()), force_N=force.sum(axis=0).tolist(),
                  moment_Nm=np.cross(x, force).sum(axis=0).tolist(), energy_J=energy,
                  work_on_solid_J=-energy, peak_compression_m=max(0., float(d[faces].max())))
    result["compression_ceiling_m"] = result["peak_compression_m"]
    return K @ u-f-force.ravel(), [result], iteration, force.ravel()
