"""Resolved stress extrema on the thermal/mechanical tetrahedral overlay."""
from itertools import combinations

import numpy as np

from . import solid


def _invariants(stress):
    tensor = stress[:, [[0, 3, 5], [3, 1, 4], [5, 4, 2]]]
    principal = np.linalg.eigvalsh(tensor)
    normal = stress[:, :3]
    diff = normal-np.roll(normal, 1, axis=1)
    vm = np.sqrt(.5*(diff**2).sum(axis=1)+3*(stress[:, 3:]**2).sum(axis=1))
    return principal[:, 0], principal[:, 2], vm


def _isotropic_components(coords, strain, rise, alpha, mu):
    """Subtract before interpolation and before adding hydrostatic stress."""
    def differences(a):
        normal = a[..., :3]
        return normal-np.roll(normal, 1, axis=-1)

    delta = coords @ differences(strain)-rise[:, None]*differences(alpha)
    shear = coords @ strain[:, 3:]-rise[:, None]*alpha[3:]
    # Engineering shear, so off-diagonal stresses are mu * gamma.
    return np.column_stack((np.sqrt(2.)*mu*delta, np.sqrt(3.)*mu*shear))


def _isotropic_vm(coords, strain, rise, alpha, mu):
    return np.hypot.reduce(_isotropic_components(coords, strain, rise, alpha, mu), axis=1)


def _fraction(values):
    """Closed nonnegative half-space volume fraction on a simplex."""
    # Split the most negative to most positive edge at zero. Each
    # child is scaled by the fraction of that edge that it retains.
    a, b = min(values), max(values)
    if a >= 0:
        return 1.
    if b <= 0:
        return 0.
    rest = list(values)
    rest.remove(a)
    rest.remove(b)
    rest.append(0.)
    return (b/(b-a)*_fraction(rest+[b]) + (-a)/(b-a)*_fraction(rest+[a]))


def _band_volume(score, field, volumes, allowance, kind, *, combine=False, separate=False,
                 reference=None):
    """Inner and outer volumes for a convex, positively homogeneous score."""
    peak = score.max() if reference is None else reference
    gap = (peak-score).reshape(-1, 4)
    keep = gap.min(axis=1) <= allowance
    gap = gap[keep]
    data = field.reshape(-1, 4, field.shape[1])[keep]
    # For any anchor r, f(x) >= f(r) - f(r-x). Bound the last
    # term by interpolation. Choose the largest inner volume per
    # tetrahedron, never sum overlapping anchor regions.
    delta = (data[:, :, None]-data[:, None, :]).reshape(-1, field.shape[1])
    if kind == "strain":
        cost = np.hypot.reduce(delta, axis=1)
    else:
        lo, hi, vm = _invariants(delta)
        cost = {"compression": -lo, "tension": hi, "tensor": vm}[kind]
    inner_gap = gap[:, :, None]+cost.reshape(-1, 4, 4)
    # Intersect with the outer half-space at vertices to avoid a
    # negative width from last-bit subadditivity defects.
    inner_gap = np.maximum(inner_gap, gap[:, None, :])
    lower = upper = 0.
    if separate:
        intervals = np.zeros((len(gap), 2))
    if combine:
        projected = _directions(data, kind)
        tails = _support_fractions(peak, allowance, kind, projected, gap)
    for i, (volume, outer, inner) in enumerate(zip(volumes[keep], gap, inner_gap, strict=True)):
        high = _fraction(list(allowance-outer))
        low = max(_fraction(list(allowance-row)) for row in inner)
        if combine:
            low = max(low, min(high, tails[i]))
        if separate:
            intervals[i] = low, high
        upper += volume*high
        lower += volume*low
    if separate:
        out = np.zeros((len(keep), 2))
        out[keep] = intervals
        return out
    return [float(lower), float(upper)]


def _projections(score, field, allowance, kind):
    """Four linear minorants per active piece."""
    peak = score.max()
    active = peak-score.reshape(-1, 4).max(axis=1) <= allowance
    return active, _directions(field.reshape(-1, 4, 6)[active], kind)


def _directions(data, kind):
    if kind in ("compression", "tension"):
        tensor = data[..., [[0, 3, 5], [3, 1, 4], [5, 4, 2]]]
        if kind == "compression":
            tensor = -tensor
        direction = np.linalg.eigh(tensor)[1][..., -1]
        projected = np.einsum("nai,nbij,naj->nab", direction, tensor, direction)
    else:
        if kind == "tensor":
            normals = data[..., :3]
            data = np.concatenate(((normals-np.roll(normals, 1, axis=-1))/np.sqrt(2.),
                                   np.sqrt(3.)*data[..., 3:]), axis=-1)
        norm = np.hypot.reduce(data, axis=-1, keepdims=True)
        direction = np.divide(data, norm, out=np.zeros_like(data), where=norm > 0)
        projected = direction @ data.swapaxes(1, 2)
    return projected


def _support_fractions(peak, allowance, kind, projected, gap, paired=None):
    norm = kind in ("strain", "tensor")
    if paired is None:
        paired = norm
    if paired and not norm:
        raise ValueError("absolute projections require a norm")
    if paired and allowance >= peak:
        return np.ones(len(projected))

    def residual(values):
        return allowance-np.maximum(peak-values, gap[:, None, :])

    positive = residual(projected)
    if not paired:
        return [max(_fraction(list(row)) for row in rows) for rows in positive]
    # Opposite signs are disjoint at a strictly positive threshold.
    negative = residual(-projected)
    return [max(_fraction(list(a))+_fraction(list(b))
                for a, b in zip(pos, neg, strict=True))
            for pos, neg in zip(positive, negative, strict=True)]


def _support_volume(score, field, volumes, allowance, kind, *, paired=False):
    """Select one direction per piece. Only opposite norm tails can be added."""
    active, projected = _projections(score, field, allowance, kind)
    gap = score.max()-score.reshape(-1, 4)[active]
    fractions = _support_fractions(score.max(), allowance, kind, projected, gap, paired)
    return float(sum(volume*f for volume, f in zip(volumes[active], fractions, strict=True)))


def _bisect(fields, scores, kind):
    """Split each simplex on its longest edge in the represented field."""
    edges = np.array(list(combinations(range(4), 2)))
    differences = fields[:, edges[:, 0]]-fields[:, edges[:, 1]]
    pair = edges[np.hypot.reduce(differences, axis=2).argmax(axis=1)]
    row = np.arange(len(fields))
    middle = .5*fields[row, pair[:, 0]]+.5*fields[row, pair[:, 1]]
    if kind == "strain":
        value = np.hypot.reduce(middle, axis=1)
    else:
        lo, hi, vm = _invariants(middle)
        value = {"compression": -lo, "tension": hi, "tensor": vm}[kind]
    children = fields.repeat(2, axis=0)
    values = scores.repeat(2, axis=0)
    ids = np.arange(len(children)), pair.ravel()
    children[ids] = middle.repeat(2, axis=0)
    values[ids] = value.repeat(2)
    return children, values


def _refine(fields, scores, peak, allowance, kind, depth):
    """Intersect each parent interval with the sum of its two child intervals."""
    bounds = np.zeros((len(fields), 2))
    active = peak-scores.max(axis=1) <= allowance
    if not active.any():
        return bounds, 0
    data, values = fields[active], scores[active]
    interval = _band_volume(values.ravel(), data.reshape(-1, 6), np.ones(len(data)),
                            allowance, kind, combine=True, separate=True, reference=peak)
    bounds[active] = interval
    split = bounds[:, 0] < bounds[:, 1]
    if not depth or not split.any():
        return bounds, len(data)
    children, child_scores = _bisect(fields[split], scores[split], kind)
    refined, count = _refine(children, child_scores, peak, allowance, kind, depth-1)
    average = refined.reshape(-1, 2, 2).mean(axis=1)
    bounds[split, 0] = np.maximum(bounds[split, 0], average[:, 0])
    bounds[split, 1] = np.minimum(bounds[split, 1], average[:, 1])
    if np.any(bounds[:, 0] > bounds[:, 1]):
        raise ArithmeticError("inconsistent peak-volume estimates under bisection")
    return bounds, count+len(data)


def _global_band(records, allowance, depth=0, *, threshold=None):
    """Use a shared peak, preserving each cell's own constitutive law."""
    peak = max(score.max() for _, score, *_ in records)
    cells = []
    for j, score, field, volumes, kind in records:
        # Preserve absolute thresholds directly even if peak - threshold
        # rounds back to peak in a different, highly stressed cell.
        reference = score.max() if threshold is None else threshold
        local = allowance-(peak-reference) if threshold is None else 0.
        if reference-score.max() > local:
            continue
        interval = _band_volume(score, field, volumes, local, kind, combine=True,
                                reference=reference)
        candidate = dict(cell=j, volume_inner_outer_m3=interval)
        if depth:
            refined, count = _refine(field.reshape(-1, 4, 6), score.reshape(-1, 4),
                                     reference, local, kind, depth)
            candidate.update(initial_m3=interval, evaluated_pieces=count,
                             volume_inner_outer_m3=(volumes @ refined).tolist())
        cells.append(candidate)
    total = np.sum([c["volume_inner_outer_m3"] for c in cells], axis=0) if cells else np.zeros(2)
    value = dict(allowance_Pa=allowance) if threshold is None else dict(at_least_Pa=threshold)
    return dict(peak_score_Pa=float(peak), **value,
                volume_inner_outer_m3=total.tolist(), candidates=cells)


def _thresholds(specs):
    if not isinstance(specs, dict) or not specs:
        raise ValueError("expected named stress_thresholds")
    for name, item in specs.items():
        if (not isinstance(name, str) or not name.strip() or not isinstance(item, dict)
                or set(item) != {"criterion", "at_least_Pa"}
                or item["criterion"] not in ("principal_max", "negative_principal_min", "von_mises_max")
                or type(item["at_least_Pa"]) not in (int, float) or not np.isfinite(item["at_least_Pa"])):
            raise ValueError("stress_thresholds need a stress criterion and finite at_least_Pa")
        yield name, (item["criterion"], item["at_least_Pa"])


def _limits(specs):
    if not isinstance(specs, dict) or not specs:
        raise ValueError("expected named stress limits")
    for name, item in specs.items():
        if (not isinstance(name, str) or not name or not isinstance(item, dict)
                or set(item) != {"components", "above_Pa"}):
            raise ValueError("give stress components and above_Pa per limit")
        row = np.asarray(item["components"])
        value = item["above_Pa"]
        if (row.shape != (6,) or row.dtype.kind not in "iuf" or not np.isfinite(row).all()
                or not row.any() or type(value) not in (int, float) or not np.isfinite(value)):
            raise ValueError("expected six finite stress weights with nonzero norm and a finite limit")
        yield name, (row.astype(float), float(value))


def _above(points, excess, volumes):
    """Volume, first moment and integrated excess in the open half-space."""
    from .thermal_overlap import _pieces, _fraction as leaf_fraction

    total = np.zeros(5)
    for x, e, volume in zip(points, excess, volumes, strict=True):
        if e.max() <= 0.:
            continue
        if e.min() >= 0.:
            total += volume*np.r_[1., x.mean(axis=0), e.mean()]
            continue
        for u, y in _pieces(np.eye(4), e[:, None]):
            total += volume*leaf_fraction(u)*np.r_[1., u.mean(axis=0) @ x, y.mean()]
    return total


def _near_peak(points, stress, score, allowance):
    """Outer boxes for continuous near-maximizers of a convex score.

    Within each overlay tetrahedron the score is at most its vertex
    interpolant. Intersect this linear upper bound with the peak band.
    Linear coordinate and stress extrema occur at retained vertices
    or cut edges, even when the surviving set has zero volume.
    """
    gap = (score.max()-score).reshape(-1, 4)
    keep = gap <= allowance
    data = np.column_stack((points, stress)).reshape(-1, 4, 9)
    candidates = [data[keep]]
    for i, j in combinations(range(4), 2):
        cut = keep[:, i] != keep[:, j]
        if cut.any():
            a, b = gap[cut, i], gap[cut, j]
            t = ((allowance-a)/(b-a))[:, None]
            candidates.append((1-t)*data[cut, i]+t*data[cut, j])
    values = np.vstack(candidates)
    box = np.column_stack((values.min(axis=0), values.max(axis=0)))
    return dict(allowance_Pa=allowance, point_outer_m=box[:3].tolist(),
                stress_outer_Pa=box[3:].tolist(),
                candidate_pieces=int(keep.any(axis=1).sum()))


def resolve(mesh, options, fields, pieces, limits=None, peak_band_Pa=None, peak_bisections=0,
            stress_thresholds=None):
    levels = {} if stress_thresholds is None else dict(_thresholds(stress_thresholds))
    specs = {} if limits is None else dict(_limits(limits))
    totals = {name: np.zeros(5) for name in specs}
    covered = 0.
    cells = mesh["tetrahedra"]
    xyz = np.asarray(mesh["nodes_m"], float)
    u = np.asarray(fields["displacement_m"])
    mids = {tuple(edge): value for edge, value in
            zip(fields.get("mid_edges", []), fields.get("mid_displacement_m", []), strict=True)}
    results = []
    global_bands = {}
    gap = 0.
    for j, ids in enumerate(cells):
        if not pieces[j]:
            raise ArithmeticError("missing stress volume")
        nodes = xyz[list(ids)]
        material = dict(options["materials"][options["material_ids"][j]])
        alpha, _ = solid._expansion(material)
        _, B, D, _, _ = solid._element(nodes, **material)
        disp = u[list(ids)]
        if mids:
            grad = B[:3].reshape(3, 4, 3).diagonal(axis1=0, axis2=2)
            B = solid._quadratic_B(grad, np.eye(4))
            disp = np.vstack((disp, [mids[tuple(sorted(p))] for p in combinations(ids, 2)]))
        strain = np.broadcast_to(B @ disp.ravel(), (4, 6))
        # The total stress is affine on each clipped piece. Component
        # extrema and convex peak criteria occur at its vertices.
        weights, bary, rise = zip(*pieces[j])
        coords = np.vstack(bary)
        stress = (coords @ strain-np.concatenate(rise)[:, None]*alpha) @ D.T
        mean = np.average(stress.reshape(-1, 4, 6).mean(axis=1), axis=0, weights=weights)
        gap = max(gap, float(abs(mean-fields["stress_Pa"][j]).max()))
        lo, hi, vm = _invariants(stress)
        tensor_vm = vm
        isotropic = material.get("elasticity") is None
        if isotropic:
            components = _isotropic_components(coords, strain, np.concatenate(rise), alpha, D[3, 3])
            vm = np.hypot.reduce(components, axis=1)
        where = coords @ nodes

        volumes = fields["volume_m3"][j]*np.asarray(weights)
        covered += volumes.sum()
        for name, (row, threshold) in specs.items():
            excess = stress @ row-threshold
            totals[name] += _above(where.reshape(-1, 4, 3), excess.reshape(-1, 4), volumes)

        def witness(values, k):
            return dict(value_Pa=float(values[k]), point_m=where[k].tolist(), stress_Pa=stress[k].tolist())

        results.append(dict(min_Pa=stress.min(axis=0).tolist(), max_Pa=stress.max(axis=0).tolist(),
                            principal_min=witness(lo, lo.argmin()), principal_max=witness(hi, hi.argmax()),
                            von_mises_max=witness(vm, vm.argmax())))
        peak = results[-1]["von_mises_max"]
        peak.update(method="strain_differences" if isotropic else "stress_tensor",
                    tied_vertices=_near_peak(where, stress, vm, 0.))
        if isotropic:
            peak["tensor_peak"] = witness(tensor_vm, tensor_vm.argmax())
            peak["max_method_difference_Pa"] = float(abs(vm-tensor_vm).max())
        if peak_band_Pa is not None or levels:
            bands = [(results[-1]["principal_min"], -lo, stress, "compression"),
                     (results[-1]["principal_max"], hi, stress, "tension")]
            if isotropic:
                bands.extend([(peak, vm, components, "strain"),
                              (peak["tensor_peak"], tensor_vm, stress, "tensor")])
            else:
                bands.append((peak, vm, stress, "tensor"))
            for record, score, field, kind in bands:
                name = {"tension": "principal_max", "compression": "negative_principal_min",
                        "strain": "von_mises_max", "tensor": "von_mises_max"}[kind]
                if not (isotropic and kind == "tensor"):
                    global_bands.setdefault(name, []).append((j, score, field, volumes, kind))
                if peak_band_Pa is None:
                    continue
                box = _near_peak(where, stress, score, peak_band_Pa)
                box["volume_inner_outer_m3"] = _band_volume(
                    score, field, volumes, peak_band_Pa, kind)
                inner, outer = box["volume_inner_outer_m3"]
                support = _support_volume(score, field, volumes, peak_band_Pa, kind)
                box["supported_inner_m3"] = max(inner, min(outer, support))
                if kind in ("strain", "tensor"):
                    paired = _support_volume(score, field, volumes, peak_band_Pa, kind, paired=True)
                    box["absolute_inner_m3"] = max(box["supported_inner_m3"], min(outer, paired))
                record["near_peak"] = box
    report = dict(cells=results, mean_difference_Pa=gap)
    if levels:
        report["thresholds"] = {
            name: dict(criterion=key, **_global_band(global_bands[key], 0., peak_bisections,
                                                    threshold=value))
            for name, (key, value) in levels.items()}
    if peak_band_Pa is not None:
        report["global_bands"] = {key: _global_band(rows, peak_band_Pa, peak_bisections)
                                  for key, rows in global_bands.items()}
    if specs:
        report["covered_m3"] = float(covered)
        report["above"] = {}
        for name, row in totals.items():
            v = row[0]
            report["above"][name] = dict(volume_m3=float(v), fraction=float(v/covered),
                                          centroid_m=(row[1:4]/v).tolist() if v else None,
                                          mean_excess_Pa=float(row[4]/v) if v else None)
    return report
