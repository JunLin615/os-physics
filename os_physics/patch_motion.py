"""Small rigid motion on clipped, uniformly sensitive triangulated patches."""
import numpy as np

from .overlap import solve as overlap


def _fit(frame, surface, sensor, field, tolerance):
    clipped = overlap(frame, surface, sensor, tolerance_m=tolerance,
                      require_full=False, samples=True)
    report = {key: clipped["b"][key] for key in
              ("area_m2", "uncovered_m2", "uncovered_faces", "covered_fraction")}
    report.update(covered_m2=clipped["area_m2"], plane_error_m=clipped["plane_error_m"])
    if report["uncovered_faces"]:
        return dict(report, status="incomplete"), None

    # Quadratic rule integrates squared P1 residuals on each intersection.
    xyz = np.asarray(surface["nodes_m"], float)
    ids = np.asarray(surface["triangles"])
    samples = clipped["samples"]
    nodes = ids[[s["a_face"] for s in samples]]
    shape = np.asarray([s["a_shape"] for s in samples])
    weight = np.repeat([s["weight_m2"] for s in samples], 3)/clipped["area_m2"]
    origin = xyz[0]
    points = (shape @ (xyz[nodes]-origin)).reshape(-1, 3)
    center = weight @ points
    offsets = points-center
    u = np.einsum("sij,tsjk->tsik", shape, field[:, nodes]).reshape(len(field), -1, 3)
    translation = np.einsum("p,tpi->ti", weight, u)
    relative = u-translation[:, None]
    # Solve for rotation from omega cross offset, without normal equations.
    design = np.cross(np.eye(3)[None], offsets[:, None]).transpose(0, 2, 1)
    root = np.sqrt(weight)[:, None]
    matrix = (design*root[:, :, None]).reshape(-1, 3)
    rhs = (relative*root).reshape(len(field), -1).T
    rotation, _, rank, singular = np.linalg.lstsq(matrix, rhs, rcond=None)
    if rank != 3:
        return dict(report, status="unresolved"), None
    residual = rhs-matrix @ rotation
    report.update(status="ok", centroid_m=(origin+center).tolist(),
                  rotation_condition=float(singular[0]/singular[-1]),
                  translation_m=translation.tolist(), rotation_rad=rotation.T.tolist(),
                  residual_rms_m=np.linalg.norm(residual, axis=0).tolist())
    return report, (center, translation, rotation.T)


def _statistics(t, window, values):
    start, end = window
    knots = np.r_[start, t[(start < t) & (t < end)], end]
    y = np.column_stack([np.interp(knots, t, v) for v in values.T])
    fraction = np.diff(knots)/(end-start)
    midpoint = (y[:-1]+y[1:])/2
    mean = fraction @ midpoint
    variance = fraction @ ((midpoint-mean)**2+np.diff(y, axis=0)**2/12)
    return mean.tolist(), np.sqrt(variance).tolist()


def solve(*, frame, surface, reference, sensor, times_s, displacement_m,
          window_s, tolerance_m=1e-10, frequencies_Hz=None):
    """Compare two fully covered footprints in one undeformed common frame."""
    t, window, field = [np.asarray(x, float) for x in (times_s, window_s, displacement_m)]
    if (t.ndim != 1 or len(t) < 2 or not np.isfinite(t).all() or np.any(np.diff(t) <= 0)
            or window.shape != (2,) or not t[0] <= window[0] < window[1] <= t[-1]
            or field.shape != (len(t), len(surface["nodes_m"]), 3) or not np.isfinite(field).all()):
        raise ValueError("need increasing times, covered window and finite time by node xyz motion")
    a, ref = _fit(frame, surface, reference, field, tolerance_m)
    b, target = _fit(frame, surface, sensor, field, tolerance_m)
    result = dict(frame=frame, times_s=t.tolist(), window_s=window.tolist(),
                  reference=a, sensor=b, relative=None)
    if ref is not None and target is not None:
        x, u, r = ref
        y, v, s = target
        delta = v-u-np.cross(r, y-x)
        angle = s-r
        dm, ds = _statistics(t, window, delta)
        am, ast = _statistics(t, window, angle)
        result["relative"] = dict(translation_m=delta.tolist(), rotation_rad=angle.tolist(),
                                  mean_m=dm, temporal_std_m=ds, mean_rad=am, temporal_std_rad=ast)
    if frequencies_Hz is not None:
        from .exposure_sampling import audit
        result["sampling"] = audit(t, window, frequencies_Hz)
    return result
