"""Fixed-ray readout of two passive, triangulated detector footprints."""
import numpy as np

from .transfer import _edge_correction, _xyz


def _faces(indices, count):
    faces = np.asarray(indices)
    if (faces.ndim != 2 or faces.shape[1] != 3 or not len(faces)
            or faces.dtype.kind not in "iu" or faces.min() < 0 or faces.max() >= count):
        raise ValueError("use nonempty zero-based detector triangles")
    return faces


def _quadratic(matrices, affine, deviation):
    """Solve in face coordinates with Euclidean projection onto the unit triangle."""
    # With (s,t) the last two barycentrics, edge terms are
    # 4[(1-s-t)s, st, t(1-s-t)]. Solve for s,t and forward distance together.
    coefficients = np.linalg.solve(matrices, 4*deviation.transpose(0, 2, 1))
    derivatives = np.array([[[1,0],[0,0],[0,1]],
                            [[-1,-1],[0,1],[0,0]],
                            [[0,0],[1,0],[-1,-1]]])
    # The Jacobian is affine, so the maximum vertex norm bounds it everywhere.
    bound = np.maximum.reduce([np.linalg.norm(coefficients[:, :2] @ jac, axis=(1,2))
                               for jac in derivatives])
    if np.any(bound >= 1):
        raise ValueError("quadratic face projection cannot guarantee a unique hit, refine the mesh")

    def project(values):
        xy = np.maximum(values, 0)
        edge = xy.sum(axis=1) > 1
        u = np.clip((1+values[edge,0]-values[edge,1])/2, 0, 1)
        xy[edge,0], xy[edge,1] = u, 1-u
        return xy

    xy = project(affine[:, :2])
    for iteration in range(1, 257):
        s, t = xy.T
        products = np.column_stack([(1-s-t)*s, s*t, t*(1-s-t)])
        solution = affine - np.einsum("ijk,ik->ij", coefficients, products)
        updated = project(solution[:, :2])
        if np.all(np.linalg.norm(updated-xy, axis=1) <= 1e-14*(1-bound)):
            # An exterior fixed point fails the unprojected barycentric check in _hit.
            return solution, bound, iteration
        xy = updated
    raise ValueError("quadratic face intersection did not converge, refine the mesh")


def _hit(nodes, reference, faces, origin, direction, axes, deviation=None):
    a, b, c = nodes[faces].transpose(1, 0, 2)
    u, v = b-a, c-a
    normal = np.cross(u, v)
    area = np.linalg.norm(normal, axis=1)
    if np.any(area <= 1e-12*np.linalg.norm(u, axis=1)*np.linalg.norm(v, axis=1)):
        raise ValueError("degenerate detector triangle")
    dot = normal @ direction
    ids = np.flatnonzero(abs(dot) > 1e-12*area)
    if deviation is not None and len(ids) != len(faces):
        raise ValueError("quadratic detector projection needs transverse faces")
    if not len(ids):
        return dict(status="parallel")
    # Columns are triangle edges and the negative unit ray direction.
    matrices = np.stack([u[ids], v[ids], -np.broadcast_to(direction, u[ids].shape)], axis=2)
    solution = np.linalg.solve(matrices, (origin-a[ids])[..., None])[..., 0]
    if deviation is not None:
        solution, bound, iteration = _quadratic(matrices, solution, deviation)
    s, t, distance = solution.T
    weights = np.column_stack([1-s-t, s, t])
    valid = (distance >= 0) & np.all(weights >= -1e-12, axis=1)
    if not valid.any():
        return dict(status="miss")
    candidates = np.flatnonzero(valid)
    chosen = candidates[np.argmin(distance[candidates])]
    face = ids[chosen]
    material = weights[chosen] @ reference[faces[face]]
    extra = {}
    if deviation is not None:
        w = weights[chosen]
        curved = w @ nodes[faces[face]] + (4*w*np.roll(w, -1)) @ deviation[face]
        extra = dict(iterations=iteration, contraction_bound=float(bound[face]),
                     residual_m=float(np.linalg.norm(curved-origin-distance[chosen]*direction)))
    return dict(status="hit", **extra, triangle=int(face), candidates=ids[candidates].tolist(),
                weights=weights[chosen].tolist(), distance_m=float(distance[chosen]),
                point_m=(origin+distance[chosen]*direction).tolist(),
                material_point_m=material.tolist(), uv_m=(axes @ material).tolist())


def solve(*, frame, source, origin_m, direction, axes, baseline_m, nodes_m=None,
          near, far, opaque=None, snapshots=None, base_response=None, criteria=None, spot=None, exposures=None):
    """Project calibrated material coordinates onto two common readout axes."""
    if not all(isinstance(s, str) and s.strip() for s in (frame, source)):
        raise ValueError("name the frame and source")
    if type(baseline_m) not in (int, float) or not np.isfinite(baseline_m) or baseline_m <= 0:
        raise ValueError("provide a positive calibrated baseline_m")
    origin, ray = _xyz([origin_m, direction], "origin and direction")
    axes = _xyz(axes, "axes")
    if len(axes) != 2 or not np.allclose(np.vstack([axes, ray]) @ np.vstack([axes, ray]).T,
                                         np.eye(3), atol=1e-10, rtol=0):
        raise ValueError("axes and direction must be orthonormal")
    if nodes_m is None:
        if snapshots is not None or base_response is not None:
            raise ValueError("supply only face observations for separate meshes")
        return _observations(near, far, opaque=opaque, frame=frame, source=source, origin_m=origin.tolist(),
                             criteria=criteria, spot=spot, exposures=exposures,
                             direction=ray.tolist(), axes=axes.tolist(), baseline_m=baseline_m)
    reference = _xyz(nodes_m, "nodes_m")
    patches = [_faces(f, len(reference)) for f in (near, far)]

    if opaque is not None:
        patches.append(_faces(opaque, len(reference)))

    def pair(state, start):
        nodes, deviations = state
        intersections = [_hit(nodes, reference, f, start, ray, axes, dev)
                         for f, dev in zip(patches, deviations)]
        left, right = intersections[:2]
        ok = left["status"] == right["status"] == "hit"
        if ok and left["distance_m"] >= right["distance_m"]:
            raise ValueError("place the far patch downstream of the near patch")
        if opaque is not None:
            blocker = intersections[2]
            for hit in (left, right):
                if (hit["status"] == blocker["status"] == "hit"
                        and blocker["distance_m"] <= hit["distance_m"]):
                    hit.update(status="blocked", blocker=blocker)
                    ok = False
        return dict(near=left, far=right, detected=ok)

    if spot is None:
        def measure(nodes):
            return pair(nodes, origin)
    else:
        measure = _bundle(pair, origin, axes, patches, **spot)

    zero = measure((reference, [None]*len(patches)))
    if not zero["detected"]:
        raise ValueError("require valid readings on both reference detectors")
    if base_response is not None:
        if snapshots is not None or base_response["frame"] != frame:
            raise ValueError("use one displacement source in the detector frame")
        if "observe" in base_response and base_response["observe"] != list(range(len(reference))):
            raise ValueError("use all nodes in mesh order for a base-relative reading")
        times = base_response["times_s"]
        history = base_response["relative_m"]
        if len(history) != len(times):
            raise ValueError("align times_s with relative_m")
        snapshots = [dict(index=i, time_s=t, structure=dict(frame=frame, displacement_m=d))
                     for i, (t, d) in enumerate(zip(times, history))]
    if not snapshots:
        raise ValueError("provide mechanical snapshots")
    rows = []
    seen = set()
    for snap in snapshots:
        fields = snap["structure"]
        i, time = snap["index"], snap["time_s"]
        if (type(i) is not int or i < 0 or i in seen or type(time) not in (int, float)
                or not np.isfinite(time)):
            raise ValueError("give distinct snapshot indices and finite times")
        seen.add(i)
        if fields["frame"] != frame or ("mid_edges" in fields) != ("mid_displacement_m" in fields):
            raise ValueError("use the same frame and linear fields or both mid_edges and mid_displacement_m")
        d = _xyz(fields["displacement_m"], "displacement_m")
        if d.shape != reference.shape:
            raise ValueError("match snapshot and mesh node counts")
        deviations = [None]*len(patches)
        if "mid_edges" in fields:
            faces = np.vstack(patches)
            ids = np.repeat(faces, 3, axis=0)
            midweights = np.tile([[.5,.5,0], [0,.5,.5], [.5,0,.5]], (len(faces),1))
            corrections = _edge_correction(faces, ids, midweights, d, fields["mid_edges"],
                                           fields["mid_displacement_m"]).reshape(-1,3,3)
            deviations = np.split(corrections, np.cumsum([len(f) for f in patches[:-1]]))
        row = measure((reference+d, deviations))
        for key in ("near", "far"):
            hit = row[key]
            if hit["status"] == "hit":
                hit["shift_m"] = (np.array(hit["uv_m"])-zero[key]["uv_m"]).tolist()
        angles = None
        if row["detected"]:
            delta = np.array(row["far"]["shift_m"])-row["near"]["shift_m"]
            angles = np.arctan2(delta, baseline_m).tolist()
        rows.append(dict(index=i, time_s=time, reading_rad=angles, **row))
    summary = _summary(rows, **({} if criteria is None else criteria))
    if spot is not None:
        summary["partial_indices"] = [r["index"] for r in sorted(rows, key=lambda r: r["time_s"])
                                      if any(r[k]["partial"] for k in ("near", "far"))]
    extra = {}
    if exposures is not None:
        if spot is None or not isinstance(exposures, list) or not exposures:
            raise ValueError("use a nonempty exposures list with a spot")
        gates = _expose(rows, zero, baseline_m, exposures)
        extra["exposures"] = gates
        extra["exposure_summary"] = _gate_errors(gates, summary)
    return dict(frame=frame, source=source, base_relative=base_response is not None, **extra,
                summary=summary,
                baseline_m=baseline_m, axes=axes.tolist(),
                direction=ray.tolist(), origin_m=origin.tolist(), reference=zero, samples=rows)


def _bundle(pair, origin, axes, patches, *, offsets_m, power_W, near, far):
    offsets, power = np.asarray(offsets_m), np.asarray(power_W)
    if (power.ndim != 1 or not len(power) or offsets.shape != (len(power), 2)
            or any(v.dtype.kind not in "iuf" or not np.isfinite(v).all() for v in (offsets, power))
            or np.any(power <= 0)):
        raise ValueError("supply transverse offsets_m pairs and matching positive power_W")
    starts = origin + offsets @ axes
    power = power.astype(float)

    def detector(faces, *, responsivity_A_W, minimum_A=0.):
        gain = np.asarray(responsivity_A_W)
        if (gain.shape not in ((), (len(faces),)) or gain.dtype.kind not in "iuf"
                or not np.isfinite(gain).all() or np.any(gain < 0)):
            raise ValueError("use nonnegative responsivity_A_W globally or per detector triangle")
        if type(minimum_A) not in (int, float) or not np.isfinite(minimum_A) or minimum_A < 0:
            raise ValueError("use a nonnegative minimum_A per detector")
        gain = np.broadcast_to(gain, (len(faces),))

        def collect(hits):
            # Independent passive planes. A miss upstream does not erase a downstream hit.
            mask = np.array([h["status"] == "hit" for h in hits])
            current = np.zeros(len(hits))
            uv = np.zeros((len(hits), 2))
            for i, h in enumerate(hits):
                if mask[i]:
                    current[i] = power[i]*gain[h["triangle"]]
                    uv[i] = h["uv_m"]
                h.update(power_W=float(power[i]), current_A=float(current[i]))
            signal = float(current.sum())
            status = ("miss" if not mask.any() else
                      "weak" if signal == 0 or signal < minimum_A else "hit")
            extra = {}
            if len(patches) > 2:
                blocked = np.array([h["status"] == "blocked" for h in hits])
                extra["blocked_W"] = float(power[blocked].sum())
            return dict(status=status, rays=hits, **extra, partial=bool(mask.any() and not mask.all()),
                        incident_W=float(power.sum()), captured_W=float(power[mask].sum()),
                        missed_W=float(power[~mask].sum()), current_A=signal, minimum_A=minimum_A,
                        optical_uv_m=np.average(uv[mask], axis=0, weights=power[mask]).tolist()
                        if mask.any() else None,
                        uv_m=(current @ uv / signal).tolist() if signal else None)
        return collect

    sensors = [detector(f, **spec) for f, spec in zip(patches, (near, far))]

    def measure(nodes):
        traces = [pair(nodes, start) for start in starts]
        row = {k: collect([trace[k] for trace in traces])
               for k, collect in zip(("near", "far"), sensors)}
        row["detected"] = all(r["status"] == "hit" for r in row.values())
        return row
    return measure


def _gate(reference,bounds,integrals):
    captured,lost,charge,u,v,blocked = integrals
    start,end = bounds
    mean = charge/(end-start)
    threshold = reference["minimum_A"]
    status = "miss" if captured == 0 else "weak" if charge == 0 or mean < threshold else "hit"
    uv = np.array([u,v])/charge if charge else None
    extra = dict(blocked_J=float(blocked)) if "blocked_W" in reference else {}
    return dict(interval_s=bounds.tolist(), **extra, captured_J=float(captured), missed_J=float(lost),
                charge_C=float(charge), mean_A=float(mean), minimum_A=threshold, status=status,
                uv_m=uv.tolist() if charge else None,
                shift_m=(uv-reference["uv_m"]).tolist() if status == "hit" else None)

def _expose(samples, reference, baseline, windows):
    """Integrate piecewise linear power, photocurrent and signed first moments."""
    rows = sorted(samples, key=lambda r: r["time_s"])
    times = np.array([r["time_s"] for r in rows], float)

    def gate(key, interval):
        bounds = np.asarray(interval)
        if (bounds.shape != (2,) or bounds.dtype.kind not in "iuf"
                or not times[0] <= bounds[0] < bounds[1] <= times[-1]):
            raise ValueError("keep both exposure intervals increasing inside the sample history")
        start, end = bounds.astype(float)
        inside = (times > start) & (times < end)
        knots = np.r_[start, times[inside], end]
        # A weak sample still deposits charge. With no signal the first moment is zero.
        data = []
        for row in rows:
            r = row[key]
            moment = r["current_A"] * np.asarray(r["uv_m"] or [0., 0.])
            data.append([r["captured_W"], r["missed_W"], r["current_A"], *moment, r.get("blocked_W", 0.)])
        values = np.array([np.interp(knots, times, col) for col in np.array(data).T])
        captured, lost, charge, u, v, blocked = (values[:, :-1]+values[:, 1:]) @ (np.diff(knots)/2)
        return _gate(reference[key],bounds,(captured,lost,charge,u,v,blocked))

    def expose(*, near_s, far_s):
        near, far = gate("near", near_s), gate("far", far_s)
        detected = near["status"] == far["status"] == "hit"
        angle = None
        if detected:
            angle = np.arctan2(np.asarray(far["shift_m"])-near["shift_m"], baseline).tolist()
        return dict(near=near, far=far, detected=detected, reading_rad=angle)

    return [expose(**window) for window in windows]


def _trace_faces(near, far, opaque=None, **calibration):
    """Combine local face histories, keeping physical and rigid-only readings separate."""
    frame = calibration["frame"]
    faces = dict(near=near, far=far)
    if opaque is not None:
        faces["opaque"] = opaque
    geometry = {}
    meshes = []
    offset = 0
    for name, face in faces.items():
        if not isinstance(face, dict) or face["frame"] != frame:
            raise ValueError("provide face observations in the detector frame")
        points = _xyz(face["points_m"], "points_m")
        meshes.append(points)
        geometry[name] = _faces(face["triangles"], len(points)).astype(int)+offset
        offset += len(points)
        if len(near["history"]) != len(face["history"]):
            raise ValueError("align near, far and opaque observation histories")
    geometry["nodes_m"] = np.vstack(meshes)
    actual, fitted = [], []
    for rows in zip(*(face["history"] for face in faces.values())):
        left = rows[0]
        motions, rigid = [], []
        for points, row in zip(meshes, rows):
            if (left["index"] != row["index"] or left.get("time_s") != row.get("time_s")
                    or left.get("time_s") is None):
                raise ValueError("match observation indices and time_s")
            displacement = _xyz(row["displacement_m"], "displacement_m")
            if points.shape != displacement.shape:
                raise ValueError("match each observation to its own nodes")
            rotation = np.asarray(row["rotation"], float)
            shift = np.asarray(row["translation_m"], float)
            if (rotation.shape != (3,3) or shift.shape != (3,)
                    or not np.isfinite(rotation).all() or np.linalg.det(rotation) <= 0
                    or not np.allclose(rotation.T @ rotation, np.eye(3), atol=1e-10, rtol=0)):
                raise ValueError("supply a proper rotation and translation per observation")
            rigid.append(points @ (rotation-np.eye(3)).T + shift)
            motions.append(displacement)
        for records, values in ((actual, motions), (fitted, rigid)):
            records.append(dict(index=left["index"], time_s=left["time_s"],
                                structure=dict(frame=frame, displacement_m=np.vstack(values))))
    output = solve(**calibration, **geometry, snapshots=actual)
    comparison = solve(**calibration, **geometry, snapshots=fitted)
    return output, comparison


def _observations(near, far, opaque=None, **calibration):
    output, comparison = _trace_faces(near, far, opaque=opaque, **calibration)
    for row, fit in zip(output["samples"]+output.get("exposures", []),
                        comparison["samples"]+comparison.get("exposures", [])):
        row["rigid_reading_rad"] = fit["reading_rad"]
        row["shape_contribution_rad"] = None
        if row["detected"] and fit["detected"]:
            row["shape_contribution_rad"] = (np.array(row["reading_rad"])-fit["reading_rad"]).tolist()
    return output


def _summary(samples, *, target_rad=(0., 0.), limit_rad=None, dwell_s=0., phases=None):
    target = np.asarray(target_rad, float)
    if target.shape != (2,) or not np.isfinite(target).all():
        raise ValueError("provide two finite target_rad components")
    if (type(dwell_s) not in (int, float) or not np.isfinite(dwell_s) or dwell_s < 0
            or (dwell_s and limit_rad is None)):
        raise ValueError("use nonnegative dwell_s with a limit_rad")
    if limit_rad is not None and (type(limit_rad) not in (int, float)
                                  or not np.isfinite(limit_rad) or limit_rad < 0):
        raise ValueError("use nonnegative finite limit_rad")
    rows = sorted(samples, key=lambda s: s["time_s"])
    if any(a["time_s"] == b["time_s"] for a,b in zip(rows, rows[1:])):
        raise ValueError("use distinct detector sample times")
    missed, outside = [], []
    peak = peak_time = start = None
    for row in rows:
        t = row["time_s"]
        if not row["detected"]:
            missed.append(row["index"])
            start = None
            row["error_rad"] = None
            continue
        error = float(np.hypot(*(np.asarray(row["reading_rad"])-target)))
        row["error_rad"] = error
        if peak is None or error > peak:
            peak, peak_time = error, t
        if limit_rad is not None:
            if error > limit_rad:
                outside.append(row["index"])
                start = None
            elif start is None:
                start = t
    end = rows[-1]["time_s"]
    settled = start if start is not None and end-start >= dwell_s else None
    extra = {}
    if phases is not None:
        if not isinstance(phases, dict) or not phases:
            raise ValueError("give named settling phases")
        extra["phases"] = {}
        times = {row["time_s"]: row for row in rows}
        for name, spec in phases.items():
            if (not isinstance(spec, dict) or set(spec) != {"start_s", "end_s", "reference_s"}
                    or any(type(t) not in (float, int) or t not in times for t in spec.values())
                    or spec["start_s"] >= spec["end_s"] or limit_rad is None):
                raise ValueError("give sampled start_s < end_s, reference_s and a limit_rad")
            a, b = spec["start_s"], spec["end_s"]
            ref = times[spec["reference_s"]]["reading_rad"]
            if ref is None:
                extra["phases"][name] = dict(**spec, status="missing_reference",
                                              settled_sample_s=None, elapsed_s=None,
                                              sampled_peak_s=None, sampled_peak_rad=None)
                continue
            phase = _summary([dict(row) for row in rows if a <= row["time_s"] <= b],
                             target_rad=ref, limit_rad=limit_rad, dwell_s=dwell_s)
            onset = phase["settled_sample_s"]
            phase.update(**spec, status="unresolved" if onset is None else "settled",
                         elapsed_s=None if onset is None else onset-a)
            extra["phases"][name] = phase
    return dict(**extra, target_rad=target.tolist(), limit_rad=limit_rad, dwell_s=dwell_s,
                detected_count=len(rows)-len(missed), missed_indices=missed,
                outside_indices=outside, sampled_peak_rad=peak, sampled_peak_s=peak_time,
                settled_sample_s=settled, end_s=end)


def _gate_errors(gates, summary):
    target = np.asarray(summary["target_rad"])
    limit = summary["limit_rad"]
    missed, outside, errors = [], [], []
    for index, gate in enumerate(gates):
        if not gate["detected"]:
            missed.append(index)
            gate["error_rad"] = None
            continue
        error = float(np.hypot(*(np.asarray(gate["reading_rad"])-target)))
        gate["error_rad"] = error
        errors.append(error)
        if limit is not None and error > limit:
            outside.append(index)
    return dict(detected_count=len(errors), missed_indices=missed, outside_indices=outside,
                detected_peak_rad=max(errors, default=None),
                complete_peak_rad=None if missed else max(errors),
                margin_rad=None if missed or limit is None else limit-max(errors),
                within=None if limit is None else not (missed or outside))
