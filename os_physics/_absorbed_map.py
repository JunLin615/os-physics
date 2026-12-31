"""Map cell-average inward heat flux to a Cartesian face."""
from math import fsum

import numpy as np


def _overlap(edges, axis, shape, origin, spacing, spill):
    """Sparse target-by-source lengths. Cut at every edge of either mesh."""
    from scipy.sparse import csr_matrix
    i = "xyz".index(axis)
    target = origin[i] + spacing[i]*np.arange(shape[i]+1)
    source = np.asarray(edges, float)
    for a in (source, target):
        if (a.ndim != 1 or len(a) < 2 or not np.isfinite(a).all()
                or np.any(np.diff(a) <= 0)):
            raise ValueError("use finite strictly increasing pixel edges in metres")
    if not spill and (source[0] < target[0] or source[-1] > target[-1]):
        raise ValueError("raster extends outside the face, check registration or set allow_spill")
    cuts = np.union1d(source, target)
    cuts = cuts[(cuts >= max(source[0], target[0])) & (cuts <= min(source[-1], target[-1]))]
    if len(cuts) < 2:
        raise ValueError("raster has no overlap with the face")
    indices = tuple(np.searchsorted(a, cuts[:-1], side="right")-1 for a in (target, source))
    weights = csr_matrix((np.diff(cuts), indices), shape=(shape[i], len(source)-1))
    return weights, source, np.clip(source, target[0], target[-1])


def _moments(image, axes, plane, x, y):
    """Integrate r q dA before cell averaging, including partly covered pixels."""
    dx, dy = np.diff(x), np.diff(y)
    mx = dx*(x[:-1]+dx/2)
    my = dy*(y[:-1]+dy/2)
    moment = (dx @ image @ dy)[:, None]*plane
    moment[:, "xyz".index(axes[0])] = mx @ image @ dy
    moment[:, "xyz".index(axes[1])] = dx @ image @ my
    return moment


def absorbed_map(spec, face, frame, shape, area, times, origin, spacing, positions, *, signed=False):
    required = {"frame", "source", "axes", "flux_W_m2", "total_W"}
    if (not isinstance(spec, dict) or not required <= spec.keys()
            or spec.keys()-required-{"max_abs_error_W", "edges_m", "allow_spill", "times_s", "law"}):
        raise ValueError("face map needs frame, source, axes, flux_W_m2 and total_W")
    if (spec["frame"] != frame or not isinstance(spec["source"], str)
            or not spec["source"].strip()):
        raise ValueError("face map needs the grid frame and a nonempty source")
    canonical = "xyz".replace(face[0], "")
    axes = spec["axes"]
    if axes not in (canonical, canonical[::-1]):
        raise ValueError(f"face map axes for {face} must be {canonical} or {canonical[::-1]}")
    image = np.asarray(spec["flux_W_m2"], float)
    size = tuple(shape["xyz".index(axis)] for axis in axes)
    raster = "edges_m" in spec
    if raster:
        edges = spec["edges_m"]
        spill = spec.get("allow_spill", False)
        if type(spill) is not bool or not isinstance(edges, dict) or set(edges) != set(axes):
            raise ValueError("supply edges_m by axis name and an optional boolean allow_spill")
        (rows, x, clipped_x), (cols, y, clipped_y) = (
            _overlap(edges[a], a, shape, origin, spacing, spill) for a in axes)
        size = rows.shape[1], cols.shape[1]
    elif "allow_spill" in spec:
        raise ValueError("allow_spill requires edges_m")
    weights = None
    if "times_s" in spec or "law" in spec:
        from ._generation import log_clock, mean_weights
        times = np.asarray(times, float)
        if (times.ndim != 1 or len(times) < 2 or not np.isfinite(times).all()
                or np.any(np.diff(times) <= 0) or not {"times_s", "law"} <= spec.keys()):
            raise ValueError("a clocked face map needs times_s and law on a transient grid")
        clock, law, count = log_clock(times, spec)
        if image.shape != (count, *size):
            raise ValueError(f"face heat log needs {count} maps of shape {size}")
        weights = mean_weights(times, clock, law, count)
    elif image.shape == size:
        image = image[None, ...]
    elif times is None or image.shape != (len(times)-1, *size):
        raise ValueError(f"face map needs a {size} map or one such map per interval")
    if not np.isfinite(image).all() or (not signed and np.any(image < 0)):
        raise ValueError("require finite flux and nonnegative absorption")
    extra = {}
    if raster:
        # Integrate over intersected rectangles, never interpolate point samples.
        u, v = np.diff(clipped_x), np.diff(clipped_y)
        full = _moments(image, axes, positions[0], x, y)
        covered = _moments(image, axes, positions[0], clipped_x, clipped_y)
        source = np.array([np.diff(x) @ m @ np.diff(y) for m in image])
        outside = [(np.diff(x)-u) @ m @ np.diff(y) + u @ m @ (np.diff(y)-v) for m in image]
        if not np.isfinite(source).all() or not np.isfinite(outside).all():
            raise ValueError("nonfinite raster power")
        image = np.stack([(cols @ (rows @ m).T).T for m in image])
        extra = dict(edges_m={axes[0]: x.tolist(), axes[1]: y.tolist()},
                     covered_area_m2=float(u.sum()*v.sum()), source_W=source.tolist(),
                     outside_W=np.asarray(outside).tolist())
    if axes != canonical:
        image = image.swapaxes(1, 2)
    # Flatten in the same order as the plane extracted by thermal._grid.
    power = (1 if raster else area)*image.reshape(len(image), -1)
    if not np.isfinite(power).all():
        raise ValueError("face patch powers exceed finite range")
    declared = np.asarray(spec["total_W"], float)
    if declared.ndim == 0:
        declared = np.full(len(power), declared)
    if declared.shape != (len(power),) or not np.isfinite(declared).all() or (not signed and np.any(declared < 0)):
        raise ValueError("use finite total_W per map or scalar, nonnegative for absorption")
    total = np.array([fsum(row) for row in power])
    mapped = power @ positions
    if not raster:
        full = covered = mapped
        extra["covered_area_m2"] = float(area*len(positions))
    extra.update(source_moment_W_m=full.tolist(), covered_moment_W_m=covered.tolist(),
                 mapped_moment_W_m=mapped.tolist(), moment_change_W_m=(mapped-covered).tolist())
    mismatch = total-declared
    if raster:
        extra["mapping_residual_W"] = (total+outside-source).tolist()
    if "max_abs_error_W" in spec:
        limit = spec["max_abs_error_W"]
        if type(limit) not in (int, float) or not np.isfinite(limit) or limit < 0:
            raise ValueError("use a finite nonnegative max_abs_error_W")
        if np.any(abs(mismatch) > limit) or (raster and np.any(abs(source-declared) > limit)):
            raise ValueError(f"face power mismatch on {face} exceeds max_abs_error_W")
    if weights is not None:
        dt = np.diff(times)
        power = weights @ power
        mean = power.sum(axis=1)
        extra.update(times_s=clock.tolist(), law=law,
                     interval_mean_W=mean.tolist(),
                     interval_J=(dt*mean).tolist(),
                     interval_declared_J=(dt*(weights @ declared)).tolist(),
                     interval_mapped_moment_J_m=(dt[:, None]*(weights @ mapped)).tolist(),
                     interval_source_moment_J_m=(dt[:, None]*(weights @ full)).tolist(),
                     interval_covered_moment_J_m=(dt[:, None]*(weights @ covered)).tolist())
        if raster:
            extra.update(interval_source_J=(dt*(weights @ source)).tolist(),
                         interval_outside_J=(dt*(weights @ outside)).tolist())
    return power, dict(source=spec["source"], frame=frame, axes=axes,
                       integrated_W=total.tolist(), declared_W=declared.tolist(),
                       difference_W=mismatch.tolist(), **extra)
