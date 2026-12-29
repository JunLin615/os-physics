"""Small rigid motion on clipped, linearly weighted triangulated patches."""
import numpy as np

from .overlap import TRIANGLE_RULE, solve as overlap


# Positive degree-three rule on the clipped triangle, applied to P1
# values already available at the three overlap quadrature points.
_CUBIC = np.vstack((np.eye(3), (1-np.eye(3))/2, np.full((1, 3), 1/3)))
_TRANSFER = _CUBIC @ np.linalg.inv(TRIANGLE_RULE)
_WEIGHTS = np.array([1/20]*3+[2/15]*3+[9/20])


def _quintic_rule():
    # (r,s) -> (r,(1-r)s) adds one degree in r through its Jacobian.
    r, a = np.polynomial.legendre.leggauss(4)
    s, b = np.polynomial.legendre.leggauss(3)
    r, s = np.repeat((1+r)/2, 3), np.tile((1+s)/2, 4)
    bary = np.column_stack((r, (1-r)*s, (1-r)*(1-s)))
    return bary @ np.linalg.inv(TRIANGLE_RULE), np.outer(a, b).ravel()*(1-r)/2


_QUINTIC = _quintic_rule()


def _quadrature(samples, sensor, gains, quadratic_pose):
    shape = np.asarray([s["a_shape"] for s in samples])
    areas = 3*np.asarray([s["weight_m2"] for s in samples])
    if quadratic_pose:
        transfer, rule = _QUINTIC
        if gains is None:
            return transfer @ shape, (areas[:, None]*rule).ravel()
    elif gains is None:
        return shape, np.repeat(areas/3, 3)
    else:
        transfer, rule = _TRANSFER, _WEIGHTS
    faces = np.asarray(sensor["triangles"])[[s["b_face"] for s in samples]]
    local = transfer @ np.asarray([s["b_shape"] for s in samples])
    sensitivity = np.einsum("sij,sj->si", local, gains[faces])
    # Barycentric values at an edge can be negative by roundoff.
    weights = areas[:, None]*rule*np.maximum(sensitivity, 0.)
    return transfer @ shape, weights.ravel()


def _support(frame, surface, sensor, tolerance, quadratic_pose=False):
    sensor = dict(sensor)
    gains = sensor.pop("gains", None)
    if gains is not None:
        gains = np.asarray(gains, float)
        if (gains.shape != (len(sensor["nodes_m"]),) or not np.isfinite(gains).all()
                or np.any(gains < 0) or not np.any(gains > 0)):
            raise ValueError("need finite nonnegative nodal gains with positive maximum")
        gains = gains/gains.max()
    clipped = overlap(frame, surface, sensor, tolerance_m=tolerance,
                      require_full=False, samples=True)
    report = {key: clipped["b"][key] for key in
              ("area_m2", "uncovered_m2", "uncovered_faces", "covered_fraction")}
    report.update(covered_m2=clipped["area_m2"], plane_error_m=clipped["plane_error_m"])
    if report["uncovered_faces"]:
        return dict(report, status="incomplete"), None

    # Squared P1 residuals times linear sensitivity have degree three.
    xyz = np.asarray(surface["nodes_m"], float)
    ids = np.asarray(surface["triangles"])
    samples = clipped["samples"]
    nodes = ids[[s["a_face"] for s in samples]]
    shape, weight = _quadrature(samples, sensor, gains, quadratic_pose)
    if not weight.sum() > 0:
        return dict(report, status="unresolved"), None
    if gains is not None:
        report["effective_area_m2"] = float(weight.sum())
    weight /= weight.sum()
    return report, (xyz, nodes, shape, weight)


def _fit(frame, surface, sensor, field, tolerance):
    report, support = _support(frame, surface, sensor, tolerance)
    if support is None:
        return report, None
    return _pose(report, support, field)


def _pose(report, support, field, departures=()):
    xyz, nodes, shape, weight = support
    origin = xyz[0]
    points = (shape @ (xyz[nodes]-origin)).reshape(-1, 3)
    center = weight @ points
    offsets = points-center
    u = np.einsum("sij,tsjk->tsik", shape, field[:, nodes])
    for i, j, correction in departures:
        basis = 4*shape[:, :, i]*shape[:, :, j]
        u += basis[None, :, :, None]*correction[:, :, None, :]
    u = u.reshape(len(field), -1, 3)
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


def _moments(t, window, values):
    start, end = window
    knots = np.r_[start, t[(start < t) & (t < end)], end]
    y = np.column_stack([np.interp(knots, t, v) for v in values.T])
    fraction = np.diff(knots)/(end-start)
    midpoint = (y[:-1]+y[1:])/2
    mean = fraction @ midpoint
    centered = midpoint-mean
    change = np.diff(y, axis=0)
    covariance = centered.T @ (fraction[:, None]*centered)
    covariance += change.T @ (fraction[:, None]*change)/12
    return mean, covariance


def _statistics(t, window, values):
    mean, covariance = _moments(t, window, values)
    return mean.tolist(), np.sqrt(np.diag(covariance)).tolist()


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


def array_history(*, frame, reference, sensors, tolerance_m=1e-10, frequencies_Hz=None,
                  projections=None):
    """Fit independently sampled planes and subtract a transported reference."""
    from .exposure_sampling import audit

    def read(surface, patch, times_s, window_s, displacement_m):
        t, w, field = [np.asarray(v, float) for v in (times_s, window_s, displacement_m)]
        if (t.ndim != 1 or len(t) < 2 or np.any(np.diff(t) <= 0)
                or not np.isfinite(t).all() or w.shape != (2,)
                or not t[0] <= w[0] < w[1] <= t[-1]
                or field.shape != (len(t), len(surface["nodes_m"]), 3)
                or not np.isfinite(field).all()):
            raise ValueError("need finite histories and covered exposure on each plane")
        row, fit = _fit(frame, surface, patch, field, tolerance_m)
        row.update(times_s=t.tolist(), window_s=w.tolist())
        if frequencies_Hz is not None:
            row["sampling"] = audit(t, w, frequencies_Hz)
        motion = None
        if fit is not None:
            motion = np.column_stack(fit[1:])
            mean, _ = _statistics(t, w, motion)
            row.update(mean_m=mean[:3], mean_rad=mean[3:])
        return row, t, w, motion

    if not isinstance(sensors, dict) or not sensors:
        raise ValueError("need named sensors")
    base, t, w, motion = read(**reference)
    rows = {}
    for name, sensor in sensors.items():
        row, _, shutter, _ = read(**sensor)
        rows[name] = row
        row.update(relative=None, simultaneous=None)
        if motion is None or row["status"] != "ok":
            continue
        arm = np.subtract(row["centroid_m"], base["centroid_m"])
        transported = motion.copy()
        transported[:, :3] += np.cross(motion[:, 3:], arm)

        def compare(window):
            mean, _ = _statistics(t, window, transported)
            return dict(mean_m=np.subtract(row["mean_m"], mean[:3]).tolist(),
                        mean_rad=np.subtract(row["mean_rad"], mean[3:]).tolist())

        row["relative"] = compare(w)
        if t[0] <= shutter[0] and shutter[1] <= t[-1]:
            row["simultaneous"] = compare(shutter)
        else:
            row["simultaneous_status"] = "outside_reference_record"
    result = dict(frame=frame, reference=base, sensors=rows)
    if projections is not None:
        if not isinstance(projections, dict) or not projections:
            raise ValueError("provide named projections")
        result["projections"] = {key: _project(base, rows, **spec)
                                 for key, spec in projections.items()}
    return result


def _project(base, rows, *, weights, window_s, registration=None):
    """Integrate simultaneous signed readings with a common moving reference."""
    w = np.asarray(window_s, float)
    if (w.shape != (2,) or not np.isfinite(w).all() or w[0] >= w[1]
            or not isinstance(weights, dict) or not weights or not weights.keys() <= rows.keys()):
        raise ValueError("increasing projection window and known sensor names required")
    directions = np.asarray(list(weights.values()), float)
    if directions.shape != (len(weights), 3) or not np.isfinite(directions).all():
        raise ValueError("finite dimensionless xyz weights required")
    sensors = [rows[name] for name in weights]
    records = [base, *sensors]
    out = dict(window_s=w.tolist(), sensors=list(weights), weights=weights)
    status = [r["status"] if r["status"] != "ok" else
              "ok" if r["times_s"][0] <= w[0] < w[1] <= r["times_s"][-1]
              else "outside_record" for r in records]
    if any(s != "ok" for s in status):
        return dict(out, status="unresolved", reference_status=status[0],
                    sensor_status=status[1:])

    t = np.unique(np.concatenate([w]+[r["times_s"] for r in records]))
    t = t[(t >= w[0]) & (t <= w[1])]

    def history(record, field):
        return np.column_stack([np.interp(t, record["times_s"], col)
                                for col in np.asarray(record[field]).T])

    u = history(base, "translation_m")
    omega = history(base, "rotation_rad")
    columns, means = [], []
    for row, direction in zip(sensors, directions):
        arm = np.subtract(row["centroid_m"], base["centroid_m"])
        delta = history(row, "translation_m")-u-np.cross(omega, arm)
        columns.append(delta @ direction)
        means.append(_statistics(t, w, delta)[0])
    y = np.column_stack(columns)
    h = np.diff(t)/(w[1]-w[0])
    mid = (y[1:]+y[:-1])/2
    dev = mid-h @ mid
    dy = np.diff(y, axis=0)
    cov = dev.T @ (h[:, None]*dev)+dy.T @ (h[:, None]*dy)/12
    from math import fsum
    total = np.array([fsum(line) for line in y])
    mean, std = _statistics(t, w, total[:, None])
    if registration is not None:
        out["registration"] = _registration(directions, np.array(means),
                                            np.array(_statistics(t, w, omega)[0]),
                                            **registration)
    return dict(out, status="ok", times_s=t.tolist(), contributions_m=y.tolist(),
                displacement_m=total.tolist(), covariance_m2=cov.tolist(),
                mean_m=mean[0], temporal_std_m=std[0])


def _registration(weights, means, omega, *, cone_rad=0., datum_m=0., sensor_m=0.):
    """Bound projected mean with fixed but uncertain axes and lever arms."""
    if (not np.isfinite([cone_rad, datum_m, sensor_m]).all()
            or not 0 <= cone_rad <= np.pi or min(datum_m, sensor_m) < 0):
        raise ValueError("finite cone in [0,pi] and nonnegative offset radii required")

    def upper(vector, direction):
        # Maximize vector dot rotated direction over a spherical cap.
        scale = np.linalg.norm(direction)*np.linalg.norm(vector)
        parallel = vector @ direction
        transverse = np.linalg.norm(np.cross(vector, direction))
        if np.arctan2(transverse, parallel) <= cone_rad:
            return scale
        return parallel*np.cos(cone_rad)+transverse*np.sin(cone_rad)

    lo = -sum(upper(-v, a) for v, a in zip(means, weights))
    hi = sum(upper(v, a) for v, a in zip(means, weights))
    # A common datum shift acts on the sum of the weights. Only the
    # rotation of the axes away from nominal breaks this cancellation.
    sensitivity = np.cross(weights, omega)
    common = datum_m*np.linalg.norm(sensitivity.sum(axis=0))
    separate = sensor_m*np.linalg.norm(sensitivity, axis=1).sum()
    mixed = ((datum_m+sensor_m)*np.linalg.norm(omega)*2*np.sin(cone_rad/2)
             *np.linalg.norm(weights, axis=1).sum())
    radius = common+separate+mixed
    return dict(axis_range_m=[float(lo), float(hi)], datum_bound_m=float(common),
                sensor_bound_m=float(separate), interaction_bound_m=float(mixed),
                mean_range_m=[float(lo-radius), float(hi+radius)])


def _retime(times_s, displacement_m, drift):
    """Preserve interpolation in local time at every clock slope break."""
    t = np.asarray(times_s, float)
    u = np.asarray(displacement_m, float)
    table = np.asarray(drift, float)
    if (t.ndim != 1 or len(t) < 2 or not np.isfinite(t).all() or np.any(np.diff(t) <= 0)
            or u.ndim != 3 or len(u) != len(t) or u.shape[2] != 3
            or table.ndim != 2 or table.shape[1] != 2 or len(table) < 2
            or not np.isfinite(table).all() or np.any(np.diff(table, axis=0) <= 0)
            or table[0, 0] > t[0] or table[-1, 0] < t[-1]):
        raise ValueError("need increasing local and common clock pairs covering the record")
    local, common = table.T
    knots = np.union1d(t, local[(local > t[0]) & (local < t[-1])])
    values = np.column_stack([np.interp(knots, t, col) for col in u.reshape(len(t), -1).T])
    return np.interp(knots, local, common), values.reshape(len(knots), *u.shape[1:])


def placement_study(*, array, scenarios):
    """Reclip and refit each paired placement and acquisition-clock hypothesis.

    Shifts apply to patch nodes only. Positive clock offsets move a sample
    later on the common clock. Only common projection windows are evaluated, at their original times.
    """
    if not isinstance(scenarios, dict) or not scenarios or not array.get("projections"):
        raise ValueError("named scenarios and projections required")

    def change(record, *, offset_m=(0.,0.,0.), clock_s=0., clock_pairs_s=None):
        delta = np.asarray(offset_m, float)
        if delta.shape != (3,) or not np.isfinite(delta).all() or not np.isfinite(float(clock_s)):
            raise ValueError("finite placement xyz and clock offset required")
        patch = record["patch"]
        t = np.asarray(record["times_s"], float)
        if clock_pairs_s is not None:
            t, field = _retime(t, record["displacement_m"], clock_pairs_s)
            record = dict(record, displacement_m=field.tolist())
        t = t+float(clock_s)
        return dict(record, times_s=t.tolist(),
                    patch=dict(patch, nodes_m=(np.asarray(patch["nodes_m"])+delta).tolist()))

    def evaluate(reference=None, sensors=None):
        reference = {} if reference is None else reference
        sensors = {} if sensors is None else sensors
        if not isinstance(sensors, dict) or not sensors.keys() <= array["sensors"].keys():
            raise ValueError("unknown sensor placement")
        base = change(array["reference"], **reference)
        records = {k: change(v, **sensors.get(k, {})) for k, v in array["sensors"].items()}
        # A projection may still be supported even if a sensor's original
        # individual shutter falls outside its corrected time record.
        for record in [base, *records.values()]:
            t = record["times_s"]
            record["window_s"] = [t[0], t[-1]]
        result = array_history(**dict(array, reference=base, sensors=records, frequencies_Hz=None))

        def coverage(row):
            return {k:row[k] for k in ("status", "uncovered_faces", "covered_fraction")}
        return dict(projections=result["projections"], reference=coverage(result["reference"]),
                    sensors={k:coverage(v) for k,v in result["sensors"].items()})

    return {name:evaluate(**spec) for name,spec in scenarios.items()}


def strain(*, frame, surface, patch, axis, times_s, displacement_m, window_s,
           tolerance_m=1e-10, clock_pairs_s=None, mid_edges=None, mid_displacement_m=None, readout=None,
           pose=False, frequencies_Hz=None, channel=None):
    """Directional infinitesimal strain on a fully covered planar P1 or P2 gauge."""
    t, w, field, d = [np.asarray(x, float) for x in
                      (times_s, window_s, displacement_m, axis)]
    if (mid_edges is None) != (mid_displacement_m is None):
        raise ValueError("provide both edges and midpoint histories")
    if mid_edges is not None:
        pairs = np.asarray(mid_edges)
        mid = np.asarray(mid_displacement_m, float)
        if (pairs.ndim != 2 or pairs.shape[1] != 2 or pairs.dtype.kind not in "iu"
                or not len(pairs) or pairs.min() < 0 or pairs.max() >= len(surface["nodes_m"])
                or np.any(pairs[:, 0] == pairs[:, 1]) or t.ndim != 1
                or mid.shape != (len(t), len(pairs), 3) or not np.isfinite(mid).all()):
            raise ValueError("need valid midpoint indices and finite time by edge xyz motion")
        index = {tuple(sorted(pair)): i for i, pair in enumerate(pairs)}
        if len(index) != len(pairs):
            raise ValueError("duplicate midpoint")
        if clock_pairs_s is not None:
            _, mid = _retime(t, mid, clock_pairs_s)
    if clock_pairs_s is not None:
        t, field = _retime(t, field, clock_pairs_s)
    if (t.ndim != 1 or len(t) < 2 or np.any(np.diff(t) <= 0)
            or not np.isfinite(t).all() or w.shape != (2,)
            or not t[0] <= w[0] < w[1] <= t[-1]
            or field.shape != (len(t), len(surface["nodes_m"]), 3)
            or not np.isfinite(field).all()):
        raise ValueError("need finite surface history and covered common window")
    if d.shape != (3,) or not 0 < np.linalg.norm(d) < np.inf:
        raise ValueError("need nonzero finite xyz axis")
    d = d/np.linalg.norm(d)
    if channel is not None and (not pose or not isinstance(channel, dict)):
        raise ValueError("a joint channel needs pose=true and channel settings")
    if type(pose) is not bool:
        raise ValueError("pose must be boolean")
    report, support = _support(frame, surface, patch, tolerance_m, pose and mid_edges is not None)
    departures = []
    report.update(frame=frame, times_s=t.tolist(), window_s=w.tolist(), axis=d.tolist())
    if support is None:
        return report
    if frequencies_Hz is not None:
        report["sampling"] = _clock_audit(times_s, clock_pairs_s, w, frequencies_Hz)
    xyz, nodes, shape, weight = support
    # Group clipped pieces by their original triangle.
    faces, group = np.unique(nodes, axis=0, return_inverse=True)
    mass = np.bincount(group.ravel(), weights=weight.reshape(len(nodes), -1).sum(axis=1))
    edges = xyz[faces[:, 1:]]-xyz[faces[:, :1]]
    coefficients = d @ np.linalg.pinv(edges)
    if np.max(np.linalg.norm(np.einsum("fi,fij->fj", coefficients, edges)-d, axis=1)) > 1e-7:
        raise ValueError("gauge axis must lie in the surface")
    du = field[:, faces[:, 1:]]-field[:, faces[:, :1]]
    local = np.einsum("tfi,fi->tf", du @ d, coefficients)
    if mid_edges is None:
        reading = local @ mass
        spatial = np.sqrt(((local-reading[:, None])**2) @ mass)
    else:
        # Add the derivative of 4 L_i L_j times the midpoint departure
        # from linear interpolation. Each resulting strain is affine.
        derivative = np.column_stack((-coefficients.sum(axis=1), coefficients))
        corners = np.repeat(local[:, :, None], 3, axis=2)
        for i, j in ((0, 1), (1, 2), (2, 0)):
            try:
                ids = [index[tuple(sorted(pair))] for pair in faces[:, [i, j]]]
            except KeyError as exc:
                raise ValueError("missing midpoint for covered face") from exc
            departure = mid[:, ids]-(field[:, faces[:, i]]+field[:, faces[:, j]])/2
            if pose:
                departures.append((i, j, departure[:, group.ravel()]))
            correction = 4*(departure @ d)
            corners[:, :, i] += correction*derivative[:, j]
            corners[:, :, j] += correction*derivative[:, i]
        values = np.einsum("sij,tsj->tsi", shape, corners[:, group.ravel()]).reshape(len(t), -1)
        reading = values @ weight
        spatial = np.sqrt(((values-reading[:, None])**2) @ weight)
        local = np.column_stack([np.bincount(group.ravel(), weights=row) for row in
                                 (values*weight).reshape(len(t), len(nodes), -1).sum(axis=2)]).T
        active = mass > 0
        local = local[:, active]/mass[active]
        faces, mass = faces[active], mass[active]
        report["corner_strain"] = corners[:, active].tolist()
    mean, std = _statistics(t, w, reading[:, None])
    if readout is not None:
        report["readout"] = _gauge_readout(t, reading, w, **readout)
    if pose:
        fit, motion = _pose({}, support, field, departures)
        if motion is not None:
            _, translation, rotation = motion
            fit["mean_m"], fit["temporal_std_m"] = _statistics(t, w, translation)
            fit["mean_rad"], fit["temporal_std_rad"] = _statistics(t, w, rotation)
            if channel is not None:
                report["channel"] = _channel(t, w, translation, rotation, reading, **channel)
                if readout is not None:
                    report["channel"]["filtered"] = _filtered_channel(
                        t, w, translation, rotation, reading, report["readout"], **channel)
        report["pose"] = fit
    return dict(report, strain=reading.tolist(), spatial_std=spatial.tolist(),
                mean_strain=mean[0], temporal_std=std[0],
                triangles=faces.tolist(), fractions=mass.tolist(), local_strain=local.tolist())


def solid_surface(*, frame, nodes_m, triangles, snapshots):
    """Extract one fixed solid face group for strain(), retaining edge identities."""
    xyz = np.asarray(nodes_m, float)
    ids = np.asarray(triangles)
    if (xyz.ndim != 2 or xyz.shape[1] != 3 or not np.isfinite(xyz).all()
            or ids.ndim != 2 or ids.shape[1] != 3 or not len(ids)
            or ids.dtype.kind not in "iu" or ids.min() < 0 or ids.max() >= len(xyz)
            or len(snapshots) < 2):
        raise ValueError("need solid vertices, selected faces and two or more states")
    keep = np.unique(ids)
    local = np.searchsorted(keep, ids)
    result = dict(frame=frame, surface=dict(nodes_m=xyz[keep].tolist(),
                  triangles=local.tolist()), displacement_m=[])
    quadratic = "mid_edges" in snapshots[0]
    if quadratic:
        edges = sorted({tuple(sorted((a, b))) for face in local for a, b in zip(face, np.roll(face, 1))})
        result.update(mid_edges=np.asarray(edges).tolist(), mid_displacement_m=[])
    for row in snapshots:
        u = np.asarray(row["displacement_m"], float)
        if (row["frame"] != frame or u.shape != xyz.shape or not np.isfinite(u).all()
                or ("mid_edges" in row) != quadratic or ("mid_displacement_m" in row) != quadratic):
            raise ValueError("need common solid frame, order and vertex layout")
        result["displacement_m"].append(u[keep].tolist())
        if quadratic:
            pairs = np.asarray(row["mid_edges"])
            v = np.asarray(row["mid_displacement_m"], float)
            if (pairs.ndim != 2 or pairs.shape[1] != 2 or pairs.dtype.kind not in "iu"
                    or not len(pairs) or pairs.min() < 0 or pairs.max() >= len(xyz)
                    or v.shape != (len(pairs), 3) or not np.isfinite(v).all()):
                raise ValueError("invalid solid midpoint history")
            lookup = {tuple(sorted(pair)): i for i, pair in enumerate(pairs)}
            if len(lookup) != len(pairs):
                raise ValueError("duplicate solid edge")
            try:
                rows = [lookup[keep[a], keep[b]] for a, b in edges]
            except KeyError as exc:
                raise ValueError("missing surface edge in solid") from exc
            result["mid_displacement_m"].append(v[rows].tolist())
    return result


def _gauge_readout(t, reading, window, *, tau_s, initial_strain=None):
    """Integrate a first-order electrical response, including off-knot extrema."""
    import math
    from .thermometer import _segment

    if (type(tau_s) not in (int, float) or not 0 < tau_s < np.inf
            or initial_strain is not None and (type(initial_strain) not in (int, float)
                                               or not math.isfinite(initial_strain))):
        raise ValueError("need positive finite tau_s and finite initial strain")
    value = float(reading[0]) if initial_strain is None else initial_strain
    start, end = window
    grid = np.union1d(t[t < end], window)
    signal = np.interp(grid, t, reading)
    candidates, contributions = [], []
    for i, dt in enumerate(np.diff(grid)):
        a, b = signal[i:i+2]
        next_value, average = _segment(value, a, b, dt, tau_s)
        if grid[i] >= start:
            contributions.append(average*(dt/(end-start)))
            candidates.extend([(value, grid[i]), (next_value, grid[i+1])])
            # A turning point occurs when input equals response.
            if (a < value and b > next_value) or (a > value and b < next_value):
                slope = (b-a)/dt
                offset = tau_s*math.log1p((value-a)/slope/tau_s)
                candidates.append((a+slope*offset, grid[i]+offset))
        value = next_value
    low, tl = min(candidates)
    high, th = max(candidates, key=lambda pair: pair[0])
    return dict(tau_s=tau_s, initial_strain=float(reading[0]) if initial_strain is None else initial_strain,
                mean_strain=math.fsum(contributions), min_strain=float(low), min_s=float(tl),
                max_strain=float(high), max_s=float(th), end_strain=float(value))


def _clock_audit(times_s, pairs, window, frequencies):
    """Separate sample spacing from the choice of interpolation clock."""
    from .exposure_sampling import audit
    local = np.asarray(times_s, float)
    if pairs is None:
        return audit(local, window, frequencies)
    x, y = np.asarray(pairs, float).T
    acquired = np.interp(local, x, y)
    rows = audit(acquired, window, frequencies)
    # Evaluate the actual acquisition phases only at the original samples.
    # A change in clock rate adds an interpolation knot, never a measurement.
    knots = np.union1d(local, x[(x > local[0]) & (x < local[-1])])
    common = np.interp(knots, x, y)
    start, end = window
    grid = np.r_[start, common[(common > start) & (common < end)], end]
    widths = np.diff(grid)/(end-start)
    for row in rows:
        phase = 2*np.pi*row["frequency_Hz"]*((acquired-start)-(end-start)/2)
        z = np.interp(knots, local, np.exp(1j*phase))
        values = np.interp(grid, common, z)
        gain = widths @ ((values[1:]+values[:-1])/2)
        baseline = complex(*row["sampled_mean_gain"])
        row.update(local_mean_gain=[float(gain.real), float(gain.imag)],
                   worst_clock_difference=float(abs(gain-baseline)),
                   local_worst_mean_error=float(abs(gain-row["continuous_mean_gain"])))
    return rows


def _channel(t, window, translation, rotation, reading, *, axis, arm_m, strain_gain_m):
    """Project simultaneous components onto one calibrated displacement channel."""
    direction, arm = (np.asarray(v, float) for v in (axis, arm_m))
    if (direction.shape != (3,) or not 0 < np.linalg.norm(direction) < np.inf
            or arm.shape != (3,) or not np.isfinite(arm).all()
            or type(strain_gain_m) not in (int, float) or not np.isfinite(strain_gain_m)):
        raise ValueError("need nonzero xyz axis, finite arm and signed strain gain")
    direction = direction/np.linalg.norm(direction)
    parts = np.column_stack((translation @ direction, np.cross(rotation, arm) @ direction,
                             strain_gain_m*reading))
    mean, covariance = _moments(t, window, parts)
    # Accumulate the sum directly to resolve near cancellation.
    total = parts.sum(axis=1)
    average, deviation = _statistics(t, window, total[:, None])
    return dict(order=["translation", "rotation", "strain"], means_m=mean.tolist(),
                covariance_m2=covariance.tolist(), history_m=total.tolist(),
                mean_m=average[0], temporal_std_m=deviation[0])


def _filtered_channel(t, window, translation, rotation, reading, response, *,
                      axis, arm_m, strain_gain_m):
    """Combine instantaneous rigid motion and one lagged strain contribution."""
    import math
    from .thermometer import _segment

    direction = np.asarray(axis, float)
    direction = direction/np.linalg.norm(direction)
    rigid = (translation+np.cross(rotation, np.asarray(arm_m, float))) @ direction
    start, end = window
    grid = np.union1d(t[t < end], window)
    motion = np.interp(grid, t, rigid)
    signal = np.interp(grid, t, reading)
    tau = response["tau_s"]
    state = response["initial_strain"]
    nodes, weights = np.polynomial.legendre.leggauss(12)
    fractions = (nodes+1)/2
    pieces = []
    for i, dt in enumerate(np.diff(grid)):
        a, b = signal[i:i+2]
        left, right = motion[i:i+2]
        final, mean = _segment(state, a, b, dt, tau)
        if grid[i] >= start:
            x = dt/tau
            slope = right-left
            average = (left+right)/2+strain_gain_m*mean
            if x <= 1:
                # Avoid the large cancelling linear and exponential coefficients.
                values = [_segment(state, a, a+q*(b-a), q*dt, tau)[0] for q in fractions]
                centered = slope*(fractions-.5)+strain_gain_m*(np.asarray(values)-mean)
                variance = weights @ centered**2/2
            else:
                # Centered moments of A*u+B*(1-exp(-x*u)), 0 <= u <= 1.
                decay = math.exp(-x)
                e = -math.expm1(-x)/x
                cross = e/2-(e-decay)/x
                spread = (1-decay**2)/x/2-e**2
                A = slope+strain_gain_m*(b-a)
                B = strain_gain_m*(a-state-(b-a)/x)
                variance = A*A/12+2*A*B*cross+B*B*spread
            pieces.append((dt/(end-start), average, variance))
        state = final
    mean = math.fsum(w*m for w,m,_ in pieces)
    variance = math.fsum(w*(v+(m-mean)**2) for w,m,v in pieces)
    return dict(mean_m=mean, temporal_std_m=math.sqrt(variance),
                end_m=float(motion[-1]+strain_gain_m*state))
