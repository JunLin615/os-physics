"""Conservative P1 temperature transfer between two meshes of one cuboid."""
from itertools import product

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

from . import mesh


def _grid(g):
    keys = ("shape", "origin_m", "size_m", "frame", "nodes_m", "tetrahedra")
    if not isinstance(g, dict) or not all(k in g for k in keys):
        raise ValueError("use complete cuboid mesh.solve outputs")
    geometry = mesh.solve(**{k: g[k] for k in (*keys[:4], "axis_fractions", "mirror_axes") if k in g})
    x = np.asarray(g["nodes_m"])
    cells = np.asarray(g["tetrahedra"])
    if (x.dtype.kind not in "iuf" or cells.dtype.kind not in "iu"
            or not np.array_equal(x, geometry["nodes_m"])
            or not np.array_equal(cells, geometry["tetrahedra"])):
        raise ValueError("edited coordinates or tetrahedra require a new mesh")
    points = x.astype(float)[cells]
    lo = points.min(axis=1)
    size = points.max(axis=1)-lo
    volume = size.prod(axis=1)/6
    if not np.isfinite(volume).all() or np.any(volume <= 0.):
        raise ValueError("unrepresentable tetrahedron volume")
    return points, cells, volume, lo, size


def _pieces(local, target):
    """Split source edges at a violated target barycentric half-space."""
    # A fully exterior tetrahedron contributes no volume even when
    # some vertices happen to lie on the plane.
    if np.any(target.max(axis=0) <= 0):
        return
    cuts = np.flatnonzero(target.min(axis=0) < 0)
    if not len(cuts):
        yield local, target
        return
    k = cuts[0]
    i, j = target[:, k].argmin(), target[:, k].argmax()
    a = target[j, k]/(target[j, k]-target[i, k])
    p = a*local[i]+(1-a)*local[j]
    q = a*target[i]+(1-a)*target[j]
    q[k] = 0  # Preserve exact arithmetic on rational region vertices.
    # Both children inherit previous cuts. The number of strict signs
    # on this plane decreases until all surviving vertices are inside.
    for node in (i, j):
        u, v = local.copy(), target.copy()
        u[node], v[node] = p, q
        yield from _pieces(u, v)


def _fraction(local):
    """Absolute determinant of stored binary vertices, rounded only at the end."""
    # Each denominator is a power of two. Clear them one row at a time
    # to keep integer products small even on very thin clipped pieces.
    rows = []
    scale = 1
    for row in local.tolist():
        ratios = [x.as_integer_ratio() for x in row]
        d = max(q for _, q in ratios)
        rows.append([p*(d//q) for p, q in ratios])
        scale *= d
    (a, b, c, d), (e, f, g, h), (i, j, k, l), (m, n, o, p) = rows
    # Laplace expansion by the first two rows.
    det = ((a*f-b*e)*(k*p-l*o) - (a*g-c*e)*(j*p-l*n)
           + (a*h-d*e)*(j*o-k*n) + (b*g-c*f)*(i*p-l*m)
           - (b*h-d*f)*(i*o-k*m) + (c*h-d*g)*(i*n-j*m))
    return abs(det)/scale


def _candidates(points, axes, shape):
    ranges = [range(int(np.searchsorted(axis, a, side="right"))-1,
                    int(np.searchsorted(axis, b, side="left")))
              for axis, a, b in zip(axes, points.min(axis=0), points.max(axis=0))]
    for x, y, z in product(*ranges):
        offset = 6*(x+shape[0]*(y+shape[1]*z))
        yield from range(offset, offset+6)


def operators(source, target, *, rational_clip=False, exact_moments=False):
    """Return sparse volume integrals and coverage errors on two mesh.solve grids.

    cross_m3 has target rows and source columns. cell_mean maps source
    nodal values to target tetrahedral volume averages. cell_covariance
    gives four centred barycentric moments per target cell. Both grids must
    use the same box and frame. Capacities are assumed spatially uniform.
    rational_clip checks both meshes with exact stored-coordinate geometry
    before reporting floating moments and the rational_coverage audit.
    Add exact_moments to round each matrix entry once after rational assembly.
    """
    return _integrals(source, target, None, rational_clip=rational_clip, exact_moments=exact_moments)


def _integrals(source, target, T, pieces=None, rational_clip=False, exact_moments=False):
    sx, sc, sv, _, _ = _grid(source)
    tx, tc, tv, lo, size = _grid(target)
    if any(not np.array_equal(source[k], target[k]) for k in ("frame", "origin_m", "size_m")):
        raise ValueError("temperature transfer requires the same frame and extents")
    if T is not None:
        if (T.shape != (len(source["nodes_m"]),) or T.dtype.kind not in "iuf"
                or not np.isfinite(T).all()):
            raise ValueError("one finite real temperature rise per source node required")
        T = T.astype(float)
        total, offset, mean, variance = np.zeros((4, len(tc)))
    axes = [np.unique(tx[:, :, i]) for i in range(3)]
    if type(rational_clip) is not bool:
        raise ValueError("rational_clip must be boolean")
    if type(exact_moments) is not bool or (exact_moments and not rational_clip):
        raise ValueError("exact_moments is boolean and requires rational_clip")
    if exact_moments:
        from ._rational_overlay import assembled
        shape = (len(target["nodes_m"]), len(source["nodes_m"]))
        return assembled(sx, sc, tx, tc, axes, target["shape"], shape, T, pieces)
    if rational_clip:
        from ._rational_overlay import Overlay
        overlay = Overlay(sx, tx)
        if T is not None:
            nonconstant = np.zeros(len(tc), dtype=bool)
    else:
        unit = (tx-lo[:, None, :])/size[:, None, :]
        inverse = np.linalg.inv(np.concatenate((unit, np.ones((*unit.shape[:2], 1))), axis=2))
    shape = (len(target["nodes_m"]), len(source["nodes_m"]))
    rule = (np.eye(4)+1.)/20
    a, b, blocks, means = [], [], [], []
    coverage = np.zeros_like(sv)
    for i, xyz in enumerate(sx):
        for j in _candidates(xyz, axes, target["shape"]):
            if rational_clip:
                leaves = overlay.cut(i, j, xyz, tx[j])
            else:
                bary = np.column_stack(((xyz-lo[j])/size[j], np.ones(4))) @ inverse[j]
                leaves = ((u, v, _fraction(u)) for u, v in _pieces(np.eye(4), bary))
            block = np.zeros((4, 4))
            for u, v, fraction in leaves:
                term = fraction*(v.T @ rule @ u)
                if rational_clip and (np.any(term == 0) or np.any(sv[i]*term == 0)):
                    raise ArithmeticError("nonzero rational cross moment underflows")
                block += term
                if T is not None and fraction:
                    if rational_clip:
                        # A nonconstant P1 field stays nonconstant on every
                        # positive-volume intersection. Test before rounding.
                        nonconstant[j] |= np.any(T[sc[i]] != T[sc[i, 0]])
                    # Combine centred moments, avoiding <T²> - <T>².
                    # Relative to a target-local reference each linear
                    # subfield has variance sum((vertex-mean)²)/20.
                    weight = fraction*(sv[i]/tv[j])
                    if weight == 0.:
                        if rational_clip:
                            raise ArithmeticError("nonzero rational temperature weight underflows")
                        continue
                    if pieces is not None:
                        pieces[j].append((weight, v, u @ T[sc[i]]))
                    if total[j] == 0:
                        offset[j] = T[sc[i, 0]]
                    values = u @ (T[sc[i]]-offset[j])-mean[j]
                    shift = values.mean()
                    spread = values-shift
                    combined = total[j]+weight
                    variance[j] += weight*(spread @ spread/20+shift**2*(total[j]/combined))
                    mean[j] += shift*(weight/combined)
                    total[j] = combined
            share = block.sum()
            if share:
                coverage[i] += share
                a.append(j)
                b.append(i)
                blocks.append(sv[i]*block)
                means.append(sv[i]/tv[j]*block.sum(axis=0))
    if rational_clip:
        audit = overlay.check()
    left, right = tc[a], sc[b]
    local = np.asarray(blocks)/tv[a, None, None]
    local -= local.mean(axis=1, keepdims=True)
    row = 4*np.array(a)[:, None]+np.arange(4)
    covariance = coo_matrix((local.ravel(), (row.repeat(4, axis=1).ravel(),
                                             np.tile(right, (1, 4)).ravel())),
                            shape=(4*len(tc), shape[1])).tocsr()
    cross = coo_matrix((np.ravel(blocks), (left.repeat(4, axis=1).ravel(),
                                         np.tile(right, (1, 4)).ravel())), shape=shape).tocsr()
    average = coo_matrix((np.ravel(means), (np.repeat(a, 4), right.ravel())),
                         shape=(len(tc), shape[1])).tocsr()
    gram = coo_matrix(((tv[:, None, None]*rule).ravel(),
                       (tc.repeat(4, axis=1).ravel(), np.tile(tc, (1, 4)).ravel())),
                      shape=(shape[0], shape[0])).tocsr()
    source_m3 = np.bincount(sc.ravel(), weights=np.repeat(sv/4, 4), minlength=shape[1])
    result = dict(cross_m3=cross, gram_m3=gram, cell_mean=average, source_m3=source_m3,
                  cell_covariance=covariance,
                  source_coverage_error=coverage-1,
                  target_coverage_error=np.asarray(average.sum(axis=1)).ravel()-1)
    if rational_clip:
        result["rational_coverage"] = audit
    if T is not None:
        if np.any(total <= 0.) or not np.isfinite(variance).all():
            raise ArithmeticError("unresolved cell variance")
        result["cell_variance_K2"] = variance/total
        if rational_clip and np.any(nonconstant & (result["cell_variance_K2"] == 0)):
            raise ArithmeticError("nonconstant thermal cell variance lost in floating transfer")
        # Shift by a local reference to avoid coupling a large common
        # offset to numerical coverage errors in the first moments.
        mixed = np.zeros((len(tc), 4))
        np.add.at(mixed, a, np.einsum("ijk,ik->ij", local, T[right]-offset[a, None]))
        result["cell_covariance_K"] = mixed-mixed.mean(axis=1, keepdims=True)
    return result


def _resolve(grid):
    if isinstance(grid, dict) and not {"nodes_m", "tetrahedra"}.intersection(grid):
        required = {"shape", "size_m", "frame"}
        if not required <= grid.keys() <= required | {"origin_m", "axis_fractions", "mirror_axes"}:
            raise ValueError("use mesh parameters or a complete cuboid grid")
        return mesh.solve(**grid)
    return grid


def _regions(source, target, T, regions, rational_clip=False):
    """Clip each requested subtetrahedron against source elements."""
    from ._thermal_regions import geometry

    sx, sc, _, lo, size = _grid(source)
    tx, _, tv, _, _ = _grid(target)
    axes = [np.unique(sx[:, :, i]) for i in range(3)]
    readings = {}
    for name, j, a in geometry(regions, len(tx)):
        # Use the parent cell for candidate selection. Keep the region
        # in local coordinates and split it, even for very small volumes.
        if rational_clip:
            from ._rational_overlay import region
            candidates = _candidates(tx[j], axes, source["shape"])
            readings[name] = dict(cell=j, **region(regions[name]["barycentric"], tx[j],
                                                    candidates, sx, sc, T))
            continue
        total = mean = spread = 0.
        for i in _candidates(tx[j], axes, source["shape"]):
            unit = (sx[i]-lo[i])/size[i]
            inverse = np.linalg.inv(np.column_stack((unit, np.ones(4))))
            points = a @ ((tx[j]-lo[i])/size[i])
            bary = np.column_stack((points, np.ones(4))) @ inverse
            for u, v in _pieces(np.eye(4), bary):
                weight = _fraction(u)
                if weight == 0.:
                    continue
                if total == 0.:
                    offset = T[sc[i, 0]]
                values = v @ (T[sc[i]]-offset)-mean
                change = values.mean()
                delta = values-change
                combined = total+weight
                spread += weight*((delta @ delta)/20+change**2*(total/combined))
                mean += change*(weight/combined)
                total = combined
        if total <= 0. or not np.isfinite([mean, total, spread]).all():
            raise ArithmeticError("unresolved thermal region")
        readings[name] = dict(cell=j, volume_m3=float(tv[j]*abs(np.linalg.det(a))),
                              centroid_m=(a.mean(axis=0) @ tx[j]).tolist(),
                              rise_K=float(offset+mean), variance_K2=float(spread/total),
                              coverage_error=float(total-1))
    return readings


def _mechanics(target, data, regions, local, options):
    """One-way constant-property elastic solve with matching thermal moments."""
    from . import solid

    args = {k: target[k] for k in ("frame", "nodes_m", "tetrahedra")}
    if (not isinstance(options, dict) or not {"materials", "material_ids", "fixed"} <= options.keys()
            or options.keys() & (args.keys() | {"cell_mean_K", "cell_variance_K2", "cell_covariance_K",
                                                "delta_K", "thermal_regions"})):
        raise ValueError("mechanics needs solid properties and supports without geometry or temperatures")
    args.update(cell_mean_K=data["cell_mean_K"], cell_variance_K2=data["cell_variance_K2"],
                thermal_regions=regions)
    if options.get("order") == 2:
        args["cell_covariance_K"] = data["cell_covariance_K"]
    result = solid.solve(**args, **options)
    for name, bound in result.get("thermal_regions", {}).items():
        rise = local[name]["rise_K"]
        slope = np.asarray(bound["stress_per_K_Pa"])
        stress = np.asarray(bound["stress_Pa"])+(rise-bound["rise_K"])*slope
        bound.update(resolved_rise_K=rise, resolved_stress_Pa=stress.tolist())
    for name, bound in result.get("thermal_region_weights", {}).items():
        weights = options["thermal_region_weights"][name]
        w = np.asarray(list(weights.values()), float)
        members = [result["thermal_regions"][k] for k in weights]
        bound.update(resolved_rise_K=float(w @ [x["resolved_rise_K"] for x in members]),
                     resolved_stress_Pa=(w @ [x["resolved_stress_Pa"] for x in members]).tolist())
    return result


def solve(source, target, rise_K, capacity_J_m3K, *, fit=False, thermal_regions=None, mechanics=None,
          stress_extrema=False, stress_limits=None, peak_band_Pa=None, stress_points=None,
          peak_bisections=0, stress_traces=None, stress_thresholds=None, stress_sections=None,
          rational_clip=False, section_meter=None, exact_moments=False,
          exact_projection=False):
    """Transfer one nodal rise field and report integrated heat in joules."""
    if (type(fit) is not bool or not np.isscalar(capacity_J_m3K)
            or np.asarray(capacity_J_m3K).dtype.kind not in "iuf" or not 0 < capacity_J_m3K < np.inf):
        raise ValueError("positive finite uniform volumetric heat capacity and boolean fit required")
    if type(exact_projection) is not bool or (exact_projection and exact_moments is not True):
        raise ValueError("exact_projection is boolean and requires exact_moments")
    T = np.asarray(rise_K)
    source, target = _resolve(source), _resolve(target)
    if peak_band_Pa is not None and (type(peak_band_Pa) not in (int, float)
                                     or not 0 <= peak_band_Pa < np.inf):
        raise ValueError("peak_band_Pa requires a finite nonnegative stress interval")
    if (type(peak_bisections) is not int or peak_bisections < 0
            or (peak_bisections and peak_band_Pa is None and stress_thresholds is None)):
        raise ValueError("peak_bisections requires a nonnegative depth and peak_band_Pa or stress_thresholds")
    if stress_points is not None and mechanics is None:
        raise ValueError("stress_points requires mechanics")
    if stress_traces is not None and mechanics is None:
        raise ValueError("stress_traces requires mechanics")
    if section_meter is not None and stress_sections is None:
        raise ValueError("section_meter requires stress_sections")
    if stress_sections is not None and mechanics is None:
        raise ValueError("stress_sections requires mechanics")
    peaks = stress_extrema or any(x is not None for x in (stress_limits, peak_band_Pa, stress_thresholds))
    if type(stress_extrema) is not bool or (peaks and mechanics is None):
        raise ValueError("stress_extrema requires mechanics and a boolean flag")
    from collections import defaultdict
    pieces = defaultdict(list) if peaks else None
    data = _integrals(source, target, T, pieces, rational_clip, exact_moments)
    if exact_projection:
        from ._rational_overlay import project
        result, before, after = project(data["_projection"], capacity_J_m3K, fit)
    else:
        gram = data["gram_m3"]
        rhs = data["cross_m3"] @ T
        volume = np.asarray(gram.sum(axis=1)).ravel()
        result = spsolve(gram, rhs) if fit else rhs/volume
        # Integrate the source independently of the clipping operation.
        before = capacity_J_m3K*(data["source_m3"] @ T)
        after = capacity_J_m3K*(volume @ result)
    if not np.isfinite(result).all() or not np.isfinite([before, after]).all():
        raise ArithmeticError("unresolved transfer or stored heat")
    extra = {}
    if rational_clip:
        extra["rational_coverage"] = data["rational_coverage"]
    if exact_moments:
        from ._rational_overlay import projection_audit
        extra["projection_audit"] = projection_audit(
            data.pop("_projection"), result, capacity_J_m3K, fit, before, after)
        if exact_projection:
            extra["projection_audit"]["exact_projection"] = True
    means = (data["cell_mean_K"] if exact_moments else data["cell_mean"] @ T).tolist()
    if thermal_regions is not None:
        extra["thermal_regions"] = _regions(source, target, T.astype(float), thermal_regions, rational_clip)
    if mechanics is not None:
        fields = dict(data, cell_mean_K=means)
        extra["mechanics"] = _mechanics(target, fields, thermal_regions, extra.get("thermal_regions"), mechanics)
        if stress_points is not None:
            from ._material_stress import sample
            solid = extra["mechanics"]
            solid["stress_points"] = sample(source, target, T, mechanics, solid, stress_points)
        if stress_traces is not None:
            from ._material_stress import traces
            solid = extra["mechanics"]
            solid["stress_traces"] = traces(source, target, T, mechanics, solid, stress_traces)
        if stress_sections is not None:
            from ._stress_sections import sections
            solid = extra["mechanics"]
            solid["stress_sections"] = sections(source, target, T, mechanics, solid, stress_sections)
            if section_meter is not None:
                from ._section_meter import compare
                solid["section_meter"] = compare(solid["stress_sections"], section_meter)
        if peaks:
            from ._thermal_extrema import resolve
            solid = extra["mechanics"]
            solid["stress_extrema"] = resolve(target, mechanics, solid, pieces, stress_limits,
                                              peak_band_Pa, peak_bisections, stress_thresholds)
    return dict(**extra, frame=target["frame"], rise_K=result.tolist(), fit=fit,
                cell_mean_K=means,
                cell_variance_K2=data["cell_variance_K2"].tolist(),
                cell_covariance_K=data["cell_covariance_K"].tolist(),
                source_J=float(before), target_J=float(after), difference_J=float(after-before),
                source_coverage_error=float(abs(data["source_coverage_error"]).max()),
                target_coverage_error=float(abs(data["target_coverage_error"]).max()))
