"""Shared response and clock for simultaneous orthogonal detector axes."""
from fractions import Fraction

import numpy as np
from scipy.optimize import linprog

from .base_probe_cap import _partition, _repair, _support
from .base_probe_calibration import _mode_pair
from .base_probe_bins import _CentroidUnresolved, _excludes_centroid


def _center(mass, coordinates):
    return [sum(w*Fraction(x) for w, x in zip(mass, axis, strict=True)) for axis in coordinates.T]


def _trial(values, areas, cap, iterations, coordinates, radius, *, bins=None):
    return _calibrate(values, areas, cap, iterations, coordinates, radius,
                      np.empty((0, *values.shape[1:])), bins=bins)[:5]


def _calibrate(values, areas, cap, iterations, coordinates, radius, effects, *, bins=None):
    """Minimize maximum Euclidean gate norm with an optional centroid disk."""
    count = len(areas)
    size_lp = count+len(effects)
    controls = np.zeros(len(effects))
    limits = [min(Fraction(1), cap*a) for a in areas]
    seed = areas
    if bins is not None:
        from .base_probe_bins import _bin_constraints, _bin_seed
        rows_bin, rhs_bin, repair = _bin_constraints(bins, areas, limits)
        seed = _bin_seed(bins, areas, limits, coordinates, radius, rows_bin, rhs_bin, repair)
        rows_bin = np.pad(rows_bin, ((0, 0), (0, len(effects)+1)))
    bounds = [(0., float(x)) for x in limits]
    bounds += [(-1., 1.)]*len(effects)+[(None, None)]
    mass = seed
    best = np.inf
    cuts, planes = [], []
    dual = np.zeros(values.shape[1:])
    position = np.zeros(2 if coordinates is None else coordinates.shape[1])
    if radius is not None:
        nominal = np.linalg.norm(np.asarray(seed, float) @ coordinates)
        if nominal >= radius or sum(x*x for x in _center(seed, coordinates)) >= Fraction(radius)**2:
            raise ArithmeticError("initial centroid unresolved")
    for _ in range(iterations):
        weights = np.asarray(mass, float)
        shift = np.einsum("n,ngi->gi", controls, effects)
        errors = np.einsum("i,ijk->jk", weights, values)+shift
        norms = np.linalg.norm(errors, axis=-1)
        j = norms.argmax()
        candidate = mass
        if radius is not None:
            center = weights @ coordinates
            size = np.linalg.norm(center)
            if size:
                planes.append(center/size)
            # Leave a small interior margin on the primal witness only.
            target = radius*(1-1.e-12)
            if size > target:
                # Mix toward a feasible seed to preserve cap and cell limits.
                alpha = Fraction(max(0., (target-nominal)/(size-nominal))) if size > nominal else 0
                candidate = [a+alpha*(w-a) for a, w in zip(seed, mass, strict=True)]
                if np.linalg.norm(np.asarray(candidate, float) @ coordinates) > radius:
                    candidate = seed
        actual = np.einsum("i,ijk->jk", np.asarray(candidate, float), values)+shift
        peak = np.linalg.norm(actual, axis=-1).max()
        if peak < best and (radius is None or
                            sum(x*x for x in _center(candidate, coordinates)) <= Fraction(radius)**2):
            best, witness, vector, bias = peak, candidate, actual, controls
        if best == 0:
            break
        direction = np.zeros_like(errors)
        if norms[j]:
            direction[j] = errors[j]/norms[j]
        cuts.append(direction)
        rows = np.einsum("dgi,sgi->ds", cuts, values)
        if len(effects):
            rows = np.column_stack((rows, np.einsum("dgi,ngi->dn", cuts, effects)))
        matrix = np.column_stack((rows, -np.ones(len(rows))))
        rhs = np.zeros(len(rows))
        if planes:
            zeros = np.zeros((len(planes), len(effects)+1))
            matrix = np.vstack((matrix, np.column_stack((planes @ coordinates.T, zeros))))
            rhs = np.r_[rhs, np.full(len(planes), radius)]
        if bins is not None:
            matrix = np.vstack((matrix, rows_bin))
            rhs = np.r_[rhs, rhs_bin]
        fit = linprog(np.r_[np.zeros(size_lp), 1.], matrix, rhs,
                      np.r_[np.ones(count), np.zeros(len(effects)+1)][None], [1.],
                      bounds=bounds, method="highs")
        if not fit.success:
            break
        multipliers = -fit.ineqlin.marginals
        proposal = np.einsum("d,dgi->gi", multipliers[:len(cuts)], cuts)
        factor = max(1., np.linalg.norm(proposal, axis=-1).sum())
        dual = proposal/factor
        if planes:
            position = multipliers[len(cuts):len(cuts)+len(planes)] @ planes/factor
        mass = _repair(fit.x[:count], limits) if bins is None else repair(fit.x[:count])
        if len(effects):
            controls = np.clip(fit.x[count:-1], -1., 1.)
        if best-fit.fun < 1.e-5:
            break
    return best, witness, vector, dual, position, bias


def group_inputs(groups, probes):
    """Validate references before collecting only requested sample arrays."""
    if not isinstance(groups, dict) or not groups or not isinstance(probes, dict):
        raise ValueError("density_groups requires named groups and relative_probes")
    data = {}
    for group in groups.values():
        if (not isinstance(group, dict) or set(group)-{"probes", "centroid_radius_m", "zero_radius_m",
                                                    "standards", "sample_standards", "rotation_knots_rad",
                                                    "channel_rotation_knots_rad", "rate_knots_ppm",
                                                    "response_cells"}
                or not isinstance(group.get("probes"), list) or len(group["probes"]) not in (2, 3)):
            raise ValueError("each group needs two or three named probes")
        if "response_cells" in group and not isinstance(group["response_cells"], dict):
            raise ValueError("response_cells requires a grid")
        for name in group["probes"]:
            if (not isinstance(name, str) or not isinstance(probes.get(name), dict)
                    or "density_cap" not in probes[name]):
                raise ValueError("each group member needs a capped response fit")
            data[name] = None
    return data


def _sample_weights(probe, knots):
    """Integrate the response of each standard at recorded sample times."""
    from .sensor_log import _samples

    if "end_logs" not in probe:
        raise ValueError("sample_standards requires end_logs on every axis")
    rows = []
    for endpoint in ("start", "end"):
        spec = probe["end_logs"][endpoint].copy()
        spec.pop("uncertainty", None)
        spec.setdefault("max_gap_s", None)
        _, t, values = _samples(scale=spec.pop("m_per_unit"), **spec)
        # The nominal log reduction already checked coverage and gaps.
        for a, b in np.asarray(probe["windows_s"], float):
            i, j = np.searchsorted(t, a, side="right")-1, np.searchsorted(t, b)
            x = values[i:j+1]
            if x.min() < knots[0] or x.max() > knots[-1]:
                raise ValueError("standards must span every contributing sample")
            split = np.r_[a, t[i+1:j], b]
            mid = ((split[:-1]-t[i:j])+(split[1:]-t[i:j]))/(2*np.diff(t[i:j+1]))
            h = np.diff(split)/(b-a)
            weight = np.r_[h*(1-mid), 0]+np.r_[0, h*mid]
            left = np.minimum(np.searchsorted(knots, x, side="right")-1, len(knots)-2)
            fraction = (x-knots[left])/(knots[left+1]-knots[left])
            basis = np.zeros(len(knots))
            np.add.at(basis, left, weight*(1-fraction))
            np.add.at(basis, left+1, weight*fraction)
            rows.append(basis)
    return np.asarray(rows).T


def _standards(group, labels, specs, ends, zero):
    from .frame import _array

    keys = set(group) & {"standards", "sample_standards"}
    if not keys:
        return None
    if len(keys) != 1 or ends is None or len(zero):
        raise ValueError("choose one calibration for absolute readings")
    key, = keys
    item = group[key]
    if not isinstance(item, dict) or set(item) != {"indicated_m", "reference_m", "radius_m"}:
        raise ValueError("give indications, reference values and radii")
    count = np.shape(item["indicated_m"])
    if len(count) != 2 or count[0] < 2 or (key == "standards" and count[0] != 2):
        raise ValueError("need two standards or two or more sample standards")
    x, y, r = (_array(item[field], (count[0], len(labels)), field)
               for field in ("indicated_m", "reference_m", "radius_m"))
    if np.any(x[:-1] >= x[1:]) or np.any(r < 0) or np.any((y+r)[:-1] >= (y-r)[1:]):
        raise ValueError("need disjoint increasing standards")
    if key == "sample_standards":
        coefficients = np.stack([_sample_weights(specs[p], x[:, i]) for i, p in enumerate(labels)], -1)
    else:
        if np.any(ends < x[0]) or np.any(ends > x[1]):
            raise ValueError("standards must span every reading")
        t = (ends.reshape(-1, len(labels))-x[0])/(x[1]-x[0])
        coefficients = np.stack([1-t, t])
    return coefficients, y, r


def _initial_history(specs, labels, rate_ppm):
    """Channel memory at both translated ends, and a uniform curvature bound."""
    first = specs[labels[0]]
    windows = np.asarray(first["windows_s"], float)*(1+rate_ppm*1.e-6)
    shifts = np.asarray(first["delay_knots_s"], float)
    values = np.zeros((len(shifts), len(windows), len(labels)))
    curve = np.zeros((len(windows), len(labels)))
    for j, label in enumerate(labels):
        lag = specs[label].get("readout", {})
        if lag.get("initial_m"):
            tau = lag["tau_s"]
            width = (windows[:, 1]-windows[:, 0])/tau
            age = (windows[None, :, 0]+shifts[:, None])/tau
            values[:, :, j] = lag["initial_m"]*np.exp(-age)*(-np.expm1(-width)/width)
            curve[:, j] = abs(values[0, :, j])/tau/tau
    return np.tile(values[:, None], (1, 1, 2, 1)), np.tile(curve, (2, 1))*1.e9


def group_results(groups, data, specs):
    from .frame import _array

    results = {}
    for name, group in groups.items():
        labels = group["probes"]
        axes = np.array([specs[p]["axis"] for p in labels], float)
        if not np.allclose(axes @ axes.T, np.eye(len(axes)), atol=2.e-12, rtol=0.):
            raise ValueError("density group axes must be orthonormal")
        first = specs[labels[0]]
        for other in labels[1:]:
            for key in ("patch_m", "tolerance_m", "sweep_uv", "delay_knots_s", "windows_s"):
                if not np.array_equal(first[key], specs[other][key]):
                    raise ValueError(f"group members must share {key}")
        radius = None
        if "centroid_radius_m" in group:
            radius = float(_array(group["centroid_radius_m"], (), "centroid_radius_m"))
            if radius <= 0:
                raise ValueError("positive centroid radius required")
        absolute = [data[p][-1] is not None for p in labels]
        if any(absolute) and not all(absolute):
            raise ValueError("all group members must use the same observation type")
        ends = (np.stack([data[p][-1] for p in labels], axis=-1)
                if all(absolute) else None)
        zero = np.empty(0)
        if "zero_radius_m" in group:
            zero = _array(group["zero_radius_m"], (len(labels),), "zero_radius_m")*1.e9
            if ends is None or np.any(zero < 0) or not np.isfinite(zero).all():
                raise ValueError("nonnegative zero radii require absolute readings")
        standards = _standards(group, labels, specs, ends, zero)
        angles = cross = None
        rows = [data[p][:-2] for p in labels]
        memory = (0., 0.)
        separate = False
        options = group.keys() & {"rotation_knots_rad", "channel_rotation_knots_rad"}
        if options:
            if len(options) != 1:
                raise ValueError("choose one rotation model")
            key, = options
            angles = np.asarray(group[key], float)
            lag = [specs[p].get("readout", {}) for p in labels]
            channel = key == "channel_rotation_knots_rad"
            if (len(labels) != 2 or (not channel and lag[0].get("tau_s") != lag[1].get("tau_s"))
                    or (not channel and ends is not None and any(item.get("initial_m") for item in lag))):
                raise ValueError("rotation needs two axes, use channel rotation for unequal lags or absolute memory")
            if (angles.ndim != 1 or len(angles) < 2 or not np.all(np.isfinite(angles))
                    or np.any(np.diff(angles) <= 0)):
                raise ValueError("provide increasing finite rotation knots")
            if channel:
                # Keep the readout of each channel and rotate only its projection.
                cross = [data[labels[0]][-2](axes[1], initial=0.),
                         data[labels[1]][-2](-axes[0], initial=0.)]
                separate = ends is not None and any(item.get("initial_m") for item in lag)
                if separate:
                    rows = [(data[p][0], *data[p][-2](axis, initial=0.))
                            for p, axis in zip(labels, axes, strict=True)]
                    memory = _initial_history(specs, labels, 0.)
        if "rate_knots_ppm" in group:
            from .base_probe_rate_fit import rate_fit

            rates = np.asarray(group["rate_knots_ppm"], float)
            if (rates.ndim != 1 or len(rates) < 2 or not np.all(np.isfinite(rates))
                    or np.any(np.diff(rates) <= 0) or rates[0] <= -1.e6):
                raise ValueError("give increasing finite rate knots with positive clock scale")
            models = []
            for rate in rates:
                if rate == 0:
                    native = [row[1:] for row in rows]
                    rotated = cross
                else:
                    override = dict(initial=0.) if separate else {}
                    native = [data[p][-2](axis, rate_ppm=rate, **override)
                              for p, axis in zip(labels, axes, strict=True)]
                    rotated = None
                    if cross is not None:
                        rotated = [data[labels[0]][-2](axes[1], rate_ppm=rate, initial=0.),
                                   data[labels[1]][-2](-axes[0], rate_ppm=rate, initial=0.)]
                models.append((native, rotated, _initial_history(specs, labels, rate) if separate else memory))
            clock = rate_fit, rates, models
        else:
            clock = None
        results[name] = _fit(rows, first, radius, ends, zero, standards, angles, cross, clock,
                             group.get("response_cells"), memory)
        if "sample_standards" in group:
            results[name]["standard_weights"] = standards[0].tolist()
        if ends is not None:
            results[name]["observed_ends_m"] = ends.tolist()
        results[name]["probes"] = labels
    return results


def _fit(rows, spec, radius, endpoints, zero, standards, angles, cross, clock, cells, memory):
    paths, samples, curvature, extra = zip(*rows, strict=True)
    controls = paths[0]["density_controls"]
    fits = [path["bounded_density_fit"] for path in paths]
    n, cap = fits[0]["subdivisions"], fits[0]["cap"]
    for path, fit in zip(paths, fits, strict=True):
        if (fit["subdivisions"] != n or fit["cap"] != cap or
                path["density_controls"] != controls or ("all_modes" in fit) != bool(extra[0])):
            raise ValueError("group members need identical coverage, cap, subdivisions and tail request")
    triangles = controls["triangles"]
    indices = np.array([row["indices"] for row in triangles])
    if endpoints is not None:
        indices = np.arange(indices.size).reshape(indices.shape)
    original = indices
    bins = None
    if cells is not None:
        from .base_probe_bins import _partition_grid, projected_lower
        triangles, bins, groups, sources, matrix = _partition_grid(triangles, cells, n)
        indices = np.arange(3*len(triangles)).reshape(-1, 3)
    areas = [Fraction(row["area"]) for row in triangles]

    def support(field):
        if bins is None:
            ids = np.arange(indices.size).reshape(indices.shape)
            return _support(field.ravel(), ids, areas, cap)
        pieces = [[(areas[i], field[i]) for i in ids] for ids, _, _ in groups]
        return float(projected_lower(pieces, [(a, b) for _, a, b in groups], cap))

    uv = np.array([[[float(Fraction(x)) for x in point] for point in row["uv"]]
                   for row in triangles])
    patch = np.asarray(spec["patch_m"], float)
    vertices = (uv-.5) @ (patch[1:]-patch[0])*1.e3
    # Work in mm for the centroid and nm for gate errors.
    radius_mm = None if radius is None else radius*1.e3
    means = _partition(n).mean(1)/n
    centers = (means @ vertices).reshape(-1, 3)
    masses = [a/n**2 for a in areas for _ in means]
    observed = np.stack([f["observed_change_m"] for f in fits], axis=1)
    if endpoints is not None:
        # Even equal contrast weights can have different absolute values.
        observed = endpoints.reshape(-1, len(rows))
    effects = np.empty((0, *observed.shape))
    if len(zero):
        effects = np.broadcast_to(np.diag(zero)[:, None, :], (len(zero), *observed.shape))
    if standards is not None:
        coefficients, y, r = standards
        observed = np.einsum("sgi,si->gi", coefficients, y)
        # Subtract the calibrated indication. Keep each end value common
        # to all gates and both aperture positions.
        effects = -1.e9*np.einsum("sgi,si,ij->sjgi", coefficients, r, np.eye(len(rows)))
        effects = effects.reshape(-1, *observed.shape)
    shifts = np.asarray(spec["delay_knots_s"], float)

    def average(values):
        return np.einsum("si,tigd->tsgd", means, values[indices]).reshape(
            -1, *observed.shape)

    # In nominal coordinates observations and calibration effects rotate
    # together. The unknown mechanical trace keeps its original axes.
    rotations = []
    if angles is not None and cross is None:
        for theta in angles:
            c, s = np.cos(theta), np.sin(theta)
            R = np.array([[c, -s], [s, c]])
            rotations.append((observed @ R.T, effects @ R.T))
        scale = np.linalg.norm(observed, axis=1)*1.e9+np.linalg.norm(effects, axis=2).sum(0)

    def traces(samples, curvature, extra, complete):
        pairs = [[_mode_pair(p) if complete else (p["predicted_m"],)*2 for p in row]
                 for row in samples]
        if any(pair is None for row in pairs for pair in row):
            return None
        bounds = np.asarray(pairs).transpose(2, 3, 1, 4, 0)
        if endpoints is not None:
            bounds = bounds.reshape(2, len(shifts), original.size, *observed.shape)
        bending = np.asarray(curvature)
        if complete:
            bending = bending+extra
        bending = bending.transpose(1, 2, 0)*1.e9
        if endpoints is not None:
            bending = bending.reshape(original.size, *observed.shape)
        if bins is not None:
            # Nonnegative barycentric weights preserve intervals and
            # derivative bounds. A repeated contrast may have many locations.
            ids = original[sources]
            bounds = np.einsum("pi,kdpiga->kdpga", matrix, bounds[:, :, ids])
            bending = np.einsum("pi,piga->pga", matrix, bending[ids])
        return bounds, bending

    def candidates(low, high, response):
        trials = []
        for a, b in zip(low, high, strict=True):
            left, right = average(a), average(b)
            try:
                _, weights, _, dual, tilt, bias = _calibrate(
                    .5*left+.5*right, masses, Fraction(cap), 20, centers, radius_mm, response, bins=bins)
            except _CentroidUnresolved as exc:
                if _excludes_centroid(exc.direction, patch, triangles, groups, cap, radius):
                    raise ValueError("response masses and cap exclude the specified centroid disk") from exc
                raise
            interval = np.einsum("s,ksgi->gik", np.asarray(weights, float), [left, right])
            interval += np.einsum("n,ngi->gi", bias, response)[:, :, None]
            peak = np.linalg.norm(abs(interval).max(2), axis=1).max()
            trials.append((peak, weights, interval, bias, dual, tilt))
        return trials

    def fit(complete, orientation=None):
        key = "all_modes" if complete else "retained"
        nominal = traces(samples, curvature, extra, complete)
        if nominal is None:
            return dict(status="inconsistent tail bounds")
        bounds, bending = nominal
        if cross is not None:
            other = traces(*zip(*cross, strict=True), complete)
            if other is None:
                return dict(status="inconsistent tail bounds")
            transverse, bend = other
            bending = np.hypot(bending, bend)+memory[1]
            angle_bend = np.hypot(abs(bounds).max(0), abs(transverse).max(0))*1.e9

            def channel_bounds(j):
                cosine, sine = np.cos(angles[j]), np.sin(angles[j])
                a = bounds if cosine >= 0 else bounds[::-1]
                b = transverse if sine >= 0 else transverse[::-1]
                return (cosine*a+sine*b+memory[0]-observed)*1.e9

            low, high = channel_bounds(orientation)
            response = effects
        else:
            target, response = (observed, effects) if orientation is None else rotations[orientation]
            low, high = (bounds-target)*1.e9
        if not np.isfinite((low, high)).all() or not np.isfinite(bending).all():
            raise ArithmeticError("nonfinite vector residual or curvature")
        trials = candidates(low, high, response)
        index = int(np.argmin([trial[0] for trial in trials]))
        floors = []
        adjacent = ([None] if orientation is None else
                    [j for j in (orientation-1, orientation+1) if 0 <= j < len(angles)])
        for i, step in enumerate(np.diff(shifts)):
            floor = max(f[key]["interval_lower_m"][i] for f in fits)*1.e9
            if endpoints is not None:
                # A change is the difference of two residuals.
                floor *= .5
            if standards is not None or angles is not None:
                # A nominal change does not bound a recalibrated or rotated fit.
                floor = 0.
            local = [floor]*len(adjacent)
            for *_, dual, tilt in trials[i:i+2]:
                ends = np.where(dual < 0, high[i:i+2], low[i:i+2])
                scalar = np.einsum("dvgi,gi->dv", ends, dual)
                scalar -= np.einsum("vgi,gi->v", bending, abs(dual))*step**2/8
                fields = scalar[:, indices]
                if radius_mm is not None:
                    fields += vertices @ tilt-radius_mm*np.linalg.norm(tilt)
                # Equal contrast weights can occur at distinct coordinates.
                base = min(support(v) for v in fields)
                here = -abs(np.einsum("gi,ngi->n", dual, response)).sum()
                for j, neighbor in enumerate(adjacent):
                    allowance = here
                    if neighbor is not None and cross is not None:
                        # Interpolate rotation at the two delay ends, then delay.
                        # Use one dual direction over both angle endpoints.
                        a, b = channel_bounds(neighbor)
                        side = np.where(dual < 0, b[i:i+2], a[i:i+2])
                        level = np.einsum("dvgi,gi->dv", side, dual)
                        level -= np.einsum("vgi,gi->v", bending, abs(dual))*step**2/8
                        chord = np.einsum("dvgi,gi->dv", angle_bend[i:i+2], abs(dual))
                        chord *= (angles[neighbor]-angles[orientation])**2/8
                        values = np.minimum(scalar, level)[:, indices]-chord[:, indices]
                        if radius_mm is not None:
                            values += vertices @ tilt-radius_mm*np.linalg.norm(tilt)
                        limit = min(support(v) for v in values)
                        local[j] = max(local[j], limit+here)
                        continue
                    if neighbor is not None:
                        other, rotated = rotations[neighbor]
                        there = np.sum(dual*(target-other))*1.e9
                        there -= abs(np.einsum("gi,ngi->n", dual, rotated)).sum()
                        bend = np.linalg.norm(dual, axis=1) @ scale
                        allowance = min(here, there)-bend*(angles[neighbor]-angles[orientation])**2/8
                    local[j] = max(local[j], base+allowance)
            floors.append(local)
        floors = np.array(floors)
        if orientation is not None:
            return trials[index], index, floors
        return trials[index], index, floors[:, 0]

    def combine(complete):
        calibration = {}
        if clock is not None:
            rate_fit, rates, models = clock
            gates = np.asarray(spec["windows_s"], float)
            times = np.tile(gates[:, 1], 2 if endpoints is not None else 1)
            item = rate_fit(rates, models, complete, traces, candidates, angles, rotations,
                            observed, effects, shifts, times, indices, vertices, support, radius_mm)
            if isinstance(item, dict):
                return item
            trial, index, floors, calibration = item
        elif angles is None:
            item = fit(complete)
            if isinstance(item, dict):
                return item
            trial, index, floors = item
        else:
            items = [fit(complete, j) for j in range(len(angles))]
            if isinstance(items[0], dict):
                return items[0]
            best = min(range(len(items)), key=lambda j: items[j][0][0])
            trial, index, _ = items[best]
            boxes = np.array([np.maximum(a[2][:, -1], b[2][:, 0])
                              for a, b in zip(items[:-1], items[1:], strict=True)])
            floors = boxes.min(0)
        peak, weights, interval, bias, _, _ = trial
        if min(floors) > peak:
            raise ArithmeticError("inconsistent vector density bracket")
        if angles is not None and clock is None:
            if cross is not None:
                calibration["residual_frame"] = "channels"
            calibration.update(rotation_rad=float(angles[best]),
                               rotation_delay_lower_m=(boxes*1.e-9).tolist())
        if bins is not None:
            calibration["cell_mass"] = [str(sum(weights[i] for i in ids)) for ids, _, _ in bins]
        if len(zero):
            calibration["zero_shift_m"] = (bias*zero/1.e9).tolist()
        if standards is not None:
            reference = y+bias.reshape(y.shape)*r
            calibration["fitted_reference_m"] = reference.tolist()
            calibration["calibrated_m"] = np.einsum("sgi,si->gi", coefficients, reference).tolist()
        return dict(status="bounded", minimum_peak_m=[float(min(floors)*1.e-9), float(peak*1.e-9)],
                    interval_lower_m=(np.array(floors)*1.e-9).tolist(), delay_s=float(shifts[index]),
                    triangle_mass=list(map(str, weights)), residuals_m=(interval*1.e-9).tolist(),
                    **calibration,
                    centroid_offset_m=[float(x/1000) for x in _center(weights, centers)])

    result = dict(retained=combine(False))
    if bins is not None:
        result["response_partition"] = dict(triangles=triangles, subdivisions=n)
    if extra[0]:
        result["all_modes"] = combine(True)
    return result
