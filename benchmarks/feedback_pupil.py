"""Rebuild a Gaussian pupil at 50 digits and test changes in surface measure."""
import argparse
import json
from pathlib import Path

import numpy as np
from mpmath import mp

from .feedback_coherent import study
from .feedback_exchange import replay
from .feedback_precision import endpoints
from .feedback_temperature import spatial_range


def tangents(vertices, displacement, axial):
    """Two P2 tangent fields at the three corners. Inputs can be mp objects."""
    gradients = np.array([[-1, -1], [1, 0], [0, 1]])
    shapes = []
    for b in np.eye(3, dtype=int):
        edge = [4*(b[i]*gradients[j]+b[j]*gradients[i]) for i, j in ((0, 1), (1, 2), (2, 0))]
        shapes.append(np.vstack(((4*b[:, None]-1)*gradients, edge)).T)
    jac = np.asarray(shapes)
    return gradients.T @ vertices + jac @ displacement, jac @ axial


def area_budget(tangent, change, gain):
    """Uniform change of normalized mean for z-only motion of an xy face."""
    # The projected Jacobian is unchanged. Bound the lateral components
    # of the normal and their changes by quadratic Bernstein controls.
    a, b = tangent.transpose(1, 0, 2)
    da, db = change.transpose(1, 0, 2)
    if np.any(change[:, :, :2]):
        raise ValueError("expected axial motion only")
    def controls(a, b):
        product = np.cross(a[:, None], b[None, :])
        return (product+product.swapaxes(0, 1))/2
    start = controls(a, b)
    delta = controls(da, b)+controls(a, db)
    floor = np.min(np.sign(start[0, 0, 2])*start[:, :, 2])
    if floor <= 0:
        raise ValueError("cannot separate projected area from zero")
    slope = np.linalg.norm(start[:, :, :2], axis=2).max()/floor
    drift = np.linalg.norm(delta[:, :, :2], axis=2).max()/floor
    # Difference of squared norms divided by sum of norms and old norm.
    eps = drift*(2*slope+drift)/2
    if not eps < 1:
        raise ValueError("area variation too large for normalization")
    return float(2*eps*np.hypot(1., np.max(np.abs(gain)))/(1-eps))


def quadrature(ctx, order, fan):
    x, w = ctx.gauss_quadrature(order, "legendre")
    one = ctx.mpf(1)
    for i in range(order):
        u = (one+x[i])/2
        for j in range(order):
            v = (one+x[j])/2
            if fan:
                a = (one-u)/3
                b = (a+u*(one-v), a+u*v, a)
                for k in range(3):
                    yield b[k:]+b[:k], w[i]*w[j]*u/3
            else:
                yield ((one-u)*(one-v), u, (one-u)*v), w[i]*w[j]*(one-u)


def audit(archive, calibration, order, fan=False, precision=True):
    weights, center, waist = [1, 4, 1], [.15, .65, .2], .00013
    row, = study(archive, weights, [order], waist_m=waist, deformed=True,
                 center_bary=center, calibration=calibration, fan=fan, ray_radius=1.8)["rows"]
    sweep = row["calibration_only"]
    fields = replay(archive, include_fields=True)["assembly"]
    case = archive["request"][0]
    face, = case["triangles"]
    s = fields["structure"]
    query = archive["calls"][-1]["query"]
    layer, = query["stack"]["layers"]
    edge = {tuple(sorted(pair)): d for pair, d in zip(s["mid_edges"], s["mid_displacement_m"])}
    ctx = mp.clone()
    ctx.dps = 50
    convert = np.vectorize(ctx.mpf, otypes=[object])
    vertices = convert([case["structure"]["nodes_m"][i] for i in face])
    displacement = convert([s["displacement_m"][i] for i in face] +
                           [edge[tuple(sorted((i, j)))] for i, j in zip(face, face[1:]+face[:1])])
    change = convert([[0., 0., z] for z in sweep["axial_m"]])
    tangent, drift = tangents(vertices, displacement, change)
    result = dict(order=order, fan=fan, fixed_area=row["calibration_spatial"])
    try:
        budget = area_budget(tangent.astype(float), drift.astype(float), sweep["gain_imag"])
        result["area_allowance"] = budget
        if "gauss_bound" in result["fixed_area"]:
            result["moving_area"] = spatial_range(sweep, result["fixed_area"]["gauss_bound"],
                                                   area_allowance=budget)
        else:
            result["moving_area"] = dict(unresolved=result["fixed_area"]["unresolved"])
    except ValueError as exc:
        result["moving_area"] = dict(unresolved=str(exc))
    if not precision:
        return result
    spot = convert(center) @ vertices
    bary, mass = [], []
    for coords, weight in quadrature(ctx, order, fan):
        b = np.array(coords, object)
        distance = b @ vertices-spot
        scale = ctx.exp(-ctx.fdot(distance, distance)/ctx.mpf(waist)**2)
        bary.append(coords)
        mass.append(weight*(b @ weights)*scale)
    for sign in (0, -1, 1):
        factors = []
        slopes = (tangent+sign*drift).reshape(3, 6)
        for coords, weight in zip(bary, mass):
            a, b = (np.array(coords, object) @ slopes).reshape(2, 3)
            cross = [a[i]*b[j]-a[j]*b[i] for i, j in ((1, 2), (2, 0), (0, 1))]
            factors.append(weight*ctx.sqrt(ctx.fdot(cross, cross)))
        norm = ctx.fsum(factors)
        values = endpoints([f/norm for f in factors], bary, face, fields, layer,
                           query["reference_K"], query["wavelength_nm"], sweep,
                           signs=(sign,) if sign else (-1, 1))
        if sign:
            for entry in values:
                entry["difference_from_fixed_float"] = entry.pop("absolute_error")
        result.setdefault("moving_endpoints" if sign else "fixed_endpoints", []).extend(values)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path)
    parser.add_argument("calibration", type=Path)
    parser.add_argument("--orders", type=int, nargs="+", default=[12, 24])
    parser.add_argument("--fan", action="store_true")
    parser.add_argument("--bound-only", action="store_true")
    args = parser.parse_args()
    for order in args.orders:
        print(json.dumps(audit(json.loads(args.file.read_text()), json.loads(args.calibration.read_text()),
                               order, args.fan, not args.bound_only), allow_nan=False), flush=True)
