"""Rebalance a fixed lab beam after P2 motion moves its material intercepts."""
import argparse
import json

import numpy as np

from os_physics.feedback import iterate
from .feedback_pupil import tangents
from .feedback_stack import setup

L = .001


def nodes(state):
    edges = {tuple(sorted(k)): v for k, v in
             zip(state["mid_edges"], state["mid_displacement_m"], strict=True)}
    return np.vstack((state["displacement_m"][:3], edges[0, 1], edges[1, 2], edges[0, 2]))


def intersect(displacement, target, angle, *, follow=False):
    """Trace the line through target in the +x,+z direction on the gauge."""
    if not 0 <= angle < 90:
        raise ValueError("use front incidence")
    u = np.asarray(displacement, float)
    if u.shape != (6, 3) or not np.isfinite(u).all():
        raise ValueError("expected six finite xyz displacements")
    a = np.radians(angle)
    ray = np.array([np.sin(a), 0., np.cos(a)])
    projection = np.array([[1., 0., -np.tan(a)], [0., 1., 0.]])
    verts = L*np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]])
    jac, _ = tangents(verts, u, np.zeros_like(u))
    d = np.asarray(target[:2])/L
    p = d.copy()
    for _ in range(12):
        b = np.r_[1-p.sum(), p]
        pos = b @ verts+(b*(2*b-1)) @ u[:3]+4*(b*np.roll(b, -1)) @ u[3:]
        J = np.einsum("i,ijk->kj", b, jac)
        mismatch = projection @ pos-L*d
        if follow or np.linalg.norm(mismatch) <= 1.e-15:
            break
        p -= np.linalg.solve(projection @ J, mismatch)
    else:
        raise RuntimeError("intercept iteration unresolved")
    # Projected displacement gradient is affine. The maximum vertex norm
    # bounds the convex hull including a possible outside root estimate.
    G = projection @ np.concatenate((jac.transpose(0, 2, 1), J[None]))/L
    contraction = float(np.linalg.norm(G-np.eye(2), ord=2, axis=(1, 2)).max())
    if not follow and contraction >= 1:
        raise RuntimeError("projected face injectivity unresolved")
    if b.min() < 0:
        raise ValueError("intercept outside face")
    normal = np.cross(J[:, 0], J[:, 1])
    if normal[2] <= 0 or normal @ ray <= 0:
        raise ValueError("reversed or back-facing intercept")
    theta = np.degrees(np.arctan2(np.linalg.norm(np.cross(normal, ray)), normal @ ray))
    return dict(point_m=(b @ verts).tolist(), deformed_m=pos.tolist(), angle_deg=float(theta),
                barycentric=b.tolist(), projected_error_m=float(np.linalg.norm(mismatch)),
                gradient_norm=contraction, inward=(normal/np.linalg.norm(normal)).tolist())


def compare(angle, optical, *, edge=False, follow=False, steps=8):
    case, beam, law = setup(angle, 2)
    case["structure"]["midpoint_axes"] = []
    targets = [ray["point_m"] for ray in beam["rays"]] if edge else [
        [.0001, .00015, 0.], [.0007, .0002, 0.]]
    for ray, target in zip(beam["rays"], targets):
        ray["point_m"] = target
    trace = []
    for _ in range(steps):
        out = iterate(case, beam, optical, tolerance_K=1.e-8, **law)
        state = out["assembly"]
        row = dict(thermal=out["trace"][-1], nodal_K=state["temperature_K"])
        trace.append(row)
        try:
            hits = [intersect(nodes(state["structure"]), t, angle, follow=follow) for t in targets]
        except (ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
            return dict(trace=trace, unresolved=str(exc))
        row["hits"] = hits
        position, direction = 0., 0.
        for ray, hit in zip(beam["rays"], hits, strict=True):
            position = max(position, float(np.linalg.norm(np.subtract(ray["point_m"], hit["point_m"]))))
            direction = max(direction, abs(ray["angle_deg"]-hit["angle_deg"]))
            ray.update(point_m=hit["point_m"], angle_deg=hit["angle_deg"])
        row.update(change_m=position, change_deg=direction)
        if position < 1.e-14 and direction < 1.e-9:
            return dict(trace=trace, material_shift_m=np.subtract(
                [h["point_m"] for h in hits], targets).tolist())
    return dict(trace=trace, unresolved="intercept feedback budget")


if __name__ == "__main__":
    from os_photonics import solve
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--angles", nargs="+", type=float, default=[0., 45., 70.])
    args = parser.parse_args()
    for angle in args.angles:
        for edge, follow in ((False, True), (False, False), (True, False)):
            try:
                row = compare(angle, solve, edge=edge, follow=follow)
            except (RuntimeError, ValueError) as exc:
                row = dict(unresolved=str(exc))
            print(json.dumps(dict(angle=angle, edge=edge, follow=follow, **row), allow_nan=False),
                  flush=True)
