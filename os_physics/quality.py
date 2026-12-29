"""Compare predicted and observed displacement on identified surface points."""

import argparse
import json
from pathlib import Path

import numpy as np

from .transfer import solve as transfer, _xyz, _normals


def _ids(labels):
    if (not isinstance(labels, list) or not labels
            or any(not isinstance(x, str) or not x.strip() for x in labels)
            or len(set(labels)) != len(labels)):
        raise ValueError("provide unique nonempty string point_ids")
    return {label: i for i, label in enumerate(labels)}


def _sag_variance(points, normals, residual, sigma):
    """Linearize the same unweighted pose fit, including point/fit covariance."""
    x = points - points.mean(axis=0)
    y = x + residual
    # In fitted axes: dr_i = dq_i - mean(dq) + y_i cross dtheta.
    # Differentiating sum(x_i cross y_i) = 0 gives H dtheta = sum(x_i cross dq_i).
    H = np.eye(3) * np.sum(x*y) - y.T @ x
    if np.linalg.cond(H) > 1e12:
        raise ValueError("rotation poorly determined, improve surface point layout")
    # Row b_i maps the right hand side of the rotation equation to signed sag.
    b = np.linalg.solve(H.T, np.cross(normals, y).T).T
    variance = sigma**2
    count = len(x)
    # The derivative for point i wrt sample j is
    # (delta_ij - 1/count) n_i + b_i cross x_j. Sum its weighted squared norm.
    scatter = x.T @ (variance[:, None]*x)
    rotation = np.trace(scatter)*np.eye(3) - scatter
    direct = (1 - 2/count)*variance + variance.sum()/count**2
    cross = np.cross(b, variance[:, None]*x - (variance @ x)/count)
    total = direct + np.sum(b*(b @ rotation) + 2*normals*cross, axis=1)
    return np.maximum(total, 0)


def _fit(data, frame, labels, points, normals):
    if not isinstance(data, dict) or data.get("frame") != frame:
        raise ValueError("convert data to the declared common frame before comparison")
    for name in ("source", "uncertainty_source"):
        if not isinstance(data.get(name), str) or not data[name].strip():
            raise ValueError(f"provide nonempty {name}")
    lookup = _ids(data["point_ids"])
    if set(lookup) != set(labels):
        raise ValueError("point_ids must match the complete reference set")
    order = [lookup[name] for name in labels]
    d = _xyz(data["displacement_m"], "displacement_m")
    sigma = np.asarray(data["sigma_m"], dtype=float)
    if sigma.ndim == 0:
        sigma = np.full(len(points), sigma.item())
    if (d.shape != points.shape or sigma.shape != (len(points),)
            or not np.isfinite(sigma).all() or np.any(sigma < 0)):
        raise ValueError("provide one displacement and a nonnegative sigma_m per point")
    d, sigma = d[order], sigma[order]
    fit = transfer(operation="pose", source=data["source"], frame=frame,
                   points_m=points, displacement_m=d, normals=normals)
    var = _sag_variance(points, normals, np.asarray(fit["residual_m"]), sigma)
    fit.update(sigma_m=sigma.tolist(), uncertainty_source=data["uncertainty_source"],
               sag_sigma_m=np.sqrt(var).tolist())
    return fit, d, var


def compare(*, frame, points_m, normals, point_ids, prediction, observation):
    """Report observation minus prediction, with rigid pose removed once per field."""
    if not isinstance(observation, dict) or observation.get("kind") not in ("measured", "synthetic"):
        raise ValueError("label observation kind measured or synthetic")
    p = _xyz(points_m, "points_m")
    n = _normals(normals, len(p))
    if len(_ids(point_ids)) != len(p):
        raise ValueError("one reference point_id required per point")
    pred, a, va = _fit(prediction, frame, point_ids, p, n)
    obs, b, vb = _fit(observation, frame, point_ids, p, n)
    obs["kind"] = observation["kind"]
    raw = b - a
    diff = np.asarray(obs["residual_m"]) - pred["residual_m"]
    sag = np.sum(n*diff, axis=1)
    sigma = np.sqrt(va + vb)
    ratios = [float(e/s) if s > 0 else None for e, s in zip(sag, sigma)]
    # Map predicted pose into observed pose in bench axes.
    r = np.asarray(obs["rotation"]) @ np.asarray(pred["rotation"]).T
    t = obs["translation_m"] - r @ pred["translation_m"]
    return dict(frame=frame, point_ids=point_ids, prediction=pred, observation=obs,
                pose_delta=dict(rotation=r.tolist(), translation_m=t.tolist()),
                raw_rms_m=float(np.sqrt(np.mean(np.sum(raw**2, axis=1)))),
                residual_difference_m=diff.tolist(),
                residual_rms_m=float(np.sqrt(np.mean(np.sum(diff**2, axis=1)))),
                sag_difference_m=sag.tolist(), sag_bias_m=float(sag.mean()),
                sag_rms_m=float(np.sqrt(np.mean(sag**2))), sag_pv_m=float(np.ptp(sag)),
                sag_difference_sigma_m=sigma.tolist(), standardized_sag=ratios)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    args = parser.parse_args()
    try:
        case = json.loads(args.case.read_text(encoding="utf8"))
        print(json.dumps(compare(**case), allow_nan=False))
    except (OSError, KeyError, TypeError, ValueError, ArithmeticError, RuntimeError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
