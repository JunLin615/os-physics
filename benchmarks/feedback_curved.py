"""Rebalance a 1 W square across a quadratic edge with lab linear polarization."""
import argparse
import json

import numpy as np

from os_physics.feedback import iterate
from .feedback_linear import fraction, split
from .feedback_spot import curved_edge, spans
from .feedback_stack import setup, power
from .feedback_walk import intersect, nodes, L


def bundle(order, u, angle, azimuth):
    """Use local s polarization when azimuth is None."""
    if type(order) is not int or order < 2 or (azimuth is not None and not np.isfinite(azimuth)) or not 0 <= angle < 90:
        raise ValueError("need order >= 2, finite polarization and front incidence")
    # Check injectivity even if the entire beam misses the diagonal.
    from .feedback_pupil import tangents
    J, _ = tangents(np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]]),
                    np.asarray(u)/L, np.zeros_like(u))
    projection = np.array([[1., 0., -np.tan(np.radians(angle))], [0., 1., 0.]])
    if np.linalg.norm(projection @ J.transpose(0, 2, 1)-np.eye(2), ord=2, axis=(1, 2)).max() >= 1:
        raise RuntimeError("projected injectivity unresolved")
    g, w = np.polynomial.legendre.leggauss(order)
    rays, shares, errors = [], [], []
    for left, right, y, width in spans(u, angle):
        for t, wt in zip(left+(right-left)*(g+1)/2, w*(right-left)/2):
            for x, wx in zip(.42+width(t)*(g+1)/2, w*width(t)/2):
                hit = intersect(u, [x*L, y(t)*L], angle)
                rays.append(dict(point_m=hit["point_m"], angle_deg=hit["angle_deg"],
                                 power_W=float(wx*wt*y.deriv()(t)/.16**2),
                                 band="green", wavelength_nm=532))
                shares.append(1. if azimuth is None else fraction(angle, azimuth, hit["inward"]))
                errors.append(hit["projected_error_m"])
    polarized = split(rays, shares)
    total = sum(r["power_W"] for r in polarized)
    exact = curved_edge(u, angle)
    if abs(total-exact) > 1e-12 or total > 1+1e-12:
        raise RuntimeError("projected power mismatch")
    return polarized, dict(intercepted_W=total, missed_W=1-total, curved_W=exact,
                           s_W=sum(r["power_W"] for r in polarized if r["polarization"] == "s"),
                           points=len(rays), max_error_m=max(errors, default=None))


def balance(beam, law, nodal):
    # Reconstruct P1 loads with independent matrix optics at the returned temperatures.
    d = np.array(nodal[:3])-300
    q = np.zeros(3)
    for ray in beam["rays"]:
        xy = np.asarray(ray["point_m"][:2])/L
        b = np.r_[1-sum(xy), xy]
        q += b*power(ray, beam["stack"], float(b @ d), law["dn_per_K"], law["dk_per_K"],
                     law.get("thickness_expansion_per_K"))[2]
    return float(np.max(abs(d-60*(q.sum()+np.array([0., q[1], q[2]])))))


def study(order, angle, azimuth, optical, expand=True, steps=8):
    case, beam, law = setup(angle, 2)
    case["structure"]["midpoint_axes"] = []
    if expand:
        law["thickness_expansion_per_K"] = [3e-5, 1e-5]
    u = np.zeros((6, 3))
    trace = []
    try:
        for _ in range(steps):
            beam["rays"], row = bundle(order, u, angle, azimuth)
            trace.append(row)
            if not beam["rays"]:
                return dict(trace=trace, unresolved="beam missed")
            result = iterate(case, beam, optical, tolerance_K=1e-9, **law)
            state = result["assembly"]
            new = nodes(state["structure"])
            change = float(abs(new-u).max())
            row.update(thermal=result["trace"][-1], nodal_K=state["temperature_K"], change_m=change)
            if change < 1e-14:
                row["independent_residual_K"] = balance(beam, law, row["nodal_K"])
                return dict(trace=trace)
            u = new
    except (ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
        return dict(trace=trace, unresolved=str(exc))
    return dict(trace=trace, unresolved="geometry feedback budget")


if __name__ == "__main__":
    from os_photonics import session
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--orders", nargs="+", type=int, default=[2, 3, 4])
    parser.add_argument("--angle", type=float, default=45.)
    parser.add_argument("--azimuth", type=float, default=45.)
    args = parser.parse_args()
    with session() as solve:
        for n in args.orders:
            for expand in (False, True):
                print(json.dumps(dict(order=n, expand=expand, angle=args.angle, azimuth=args.azimuth,
                                      **study(n, args.angle, args.azimuth, solve, expand)),
                                 allow_nan=False), flush=True)
