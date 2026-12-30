"""Clip a finite laboratory beam against a heated triangular gauge."""
import argparse
import json

import numpy as np

from os_physics.feedback import iterate
from os_physics.overlap import _clip, _shape, TRIANGLE_RULE
from .feedback_pupil import tangents
from .feedback_stack import setup
from .feedback_walk import L, nodes


def tiles(n):
    for i in range(n):
        for j in range(n-i):
            low = np.array([[i, j], [i+1, j], [i, j+1]], float)
            yield low/n
            if i+j+1 < n:
                yield (low[1]+low[2]-low)/n


def footprint(n, displacement, angle, center=(.5, .5), width=.16):
    """One watt uniform square on the reference plane, xz incidence."""
    if type(n) is not int or n <= 0 or not 0 <= angle < 90 or not 0 < width < np.inf:
        raise ValueError("invalid facet count, angle or width")
    u = np.asarray(displacement)/L
    a = np.radians(angle)
    ray = np.array([np.sin(a), 0., np.cos(a)])
    project = np.array([[1., 0., -np.tan(a)], [0., 1., 0.]])
    square = center+width*np.array([[-.5, -.5], [.5, -.5], [.5, .5], [-.5, .5]])
    x = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]])
    gradients, _ = tangents(x, u, np.zeros_like(u))

    def image(uv):
        b = np.column_stack((1-uv.sum(axis=1), uv))
        d = (b*(2*b-1)) @ u[:3]+4*(b*np.roll(b, -1, axis=1)) @ u[3:]
        return uv+d @ project.T

    norm = float(np.linalg.norm(project @ gradients.transpose(0, 2, 1)-np.eye(2),
                                ord=2, axis=(1, 2)).max())
    points, powers, angles, errors = [], [], [], []
    for material in tiles(n):
        facet = image(material)
        edges = facet[1:]-facet[0]
        norm = max(norm, float(np.linalg.norm(np.linalg.solve(
            material[1:]-material[0], edges)-np.eye(2), ord=2)))
        if norm >= 1:
            raise RuntimeError("projected injectivity unresolved")
        for area, tri in _clip(square, facet):
            xy = TRIANGLE_RULE @ tri
            uv = _shape(facet, np.linalg.inv(edges), xy) @ material
            b = np.column_stack((1-uv.sum(axis=1), uv))
            J = np.einsum("qi,ijk->qjk", b, gradients)
            normals = np.cross(J[:, 0], J[:, 1])
            if np.any(normals @ ray <= 0) or np.any(normals[:, 2] <= 0):
                raise ValueError("reversed incidence")
            angles.extend(np.degrees(np.arctan2(np.linalg.norm(np.cross(normals, ray), axis=1),
                                                 normals @ ray)).tolist())
            points.extend((L*b @ x).tolist())
            errors.extend((L*np.linalg.norm(image(uv)-xy, axis=1)).tolist())
            powers.extend([float(area/(3*width**2))]*3)
    total = sum(powers)
    if total > 1+1.e-12:
        raise RuntimeError("excess intercepted power")
    report = dict(intercepted_W=total, missed_W=1-total, rays=len(points), gradient_norm=norm,
                  max_projection_defect_m=max(errors, default=None))
    return report, [dict(point_m=p, power_W=w, angle_deg=a, band="green", wavelength_nm=532,
                         polarization="s") for p, w, a in zip(points, powers, angles, strict=True)]


def spans(displacement, angle):
    """Projected horizontal integration strips for this square when only the diagonal cuts it."""
    from numpy.polynomial import Polynomial
    lo, hi = .42, .58
    u = np.asarray(displacement)/L
    d = u[:, :2].copy()
    d[:, 0] -= np.tan(np.radians(angle))*u[:, 2]
    # Quadratic Bernstein controls bound both noncutting edges.
    ctrl = 2*d[3:]-.5*(d[:3]+np.roll(d[:3], -1, axis=0))
    if np.max(abs(np.vstack((d[:3], ctrl)))) >= lo:
        raise ValueError("other edge may enter beam")
    # Parameter t goes from the x corner to the y corner.
    a, b, c = d[1]+[1., 0.], d[4]+[.5, .5], d[2]+[0., 1.]
    x, y = [Polynomial(row) for row in np.column_stack((a, 4*b-3*a-c, 2*(a+c-2*b)))]
    if min(y.deriv()(np.array([0., 1.]))) <= 0 or max(x.deriv()(np.array([0., 1.]))) >= 0:
        raise ValueError("nonmonotone projected diagonal")
    cuts = [0., 1.]
    for P in (x, y):
        for edge in (lo, hi):
            cuts.extend(float(r.real) for r in (P-edge).roots() if r.imag == 0 and 0 < r.real < 1)
    cuts.sort()
    for l, r in zip(cuts, cuts[1:]):
        mid = (l+r)/2
        if lo < y(mid) < hi and x(mid) > lo:
            right = Polynomial([hi]) if x(mid) > hi else x
            yield l, r, y, right-lo


def curved_edge(displacement, angle):
    area = 0.
    for l, r, y, width in spans(displacement, angle):
        primitive = (width*y.deriv()).integ()
        area += primitive(r)-primitive(l)
    return float(area/.16**2)


def compare(n, angle, optical, *, steps=8):
    case, beam, law = setup(angle, 2)
    case["structure"]["midpoint_axes"] = []
    displacement = np.zeros((6, 3))
    trace = []
    for _ in range(steps):
        report, beam["rays"] = footprint(n, displacement, angle)
        report["curved_W"] = curved_edge(displacement, angle)
        trace.append(report)
        if not beam["rays"]:
            return dict(trace=trace, unresolved="no intercepted power")
        data = iterate(case, beam, optical, tolerance_K=1e-8, **law)
        updated = nodes(data["assembly"]["structure"])
        delta = float(np.max(abs(updated-displacement)))
        report.update(nodal_K=data["assembly"]["temperature_K"], change_m=delta,
                      thermal=data["trace"][-1])
        if delta < 1.e-14:
            return dict(trace=trace)
        displacement = updated
    return dict(trace=trace, unresolved="footprint feedback budget")


if __name__ == "__main__":
    from os_photonics import solve
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", type=int, nargs="+", default=[1, 2, 4, 8])
    parser.add_argument("--angle", type=float, default=45.)
    args = parser.parse_args()
    for n in args.divisions:
        try:
            row = compare(n, args.angle, solve)
        except (ValueError, RuntimeError) as exc:
            row = dict(unresolved=str(exc))
        print(json.dumps(dict(n=n, angle=args.angle, **row), allow_nan=False), flush=True)
