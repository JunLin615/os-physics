"""Map cell-average inward irradiance to a matching Cartesian face."""
from math import fsum

import numpy as np


def absorbed_map(spec, face, frame, shape, area, times):
    required = {"frame", "source", "axes", "flux_W_m2", "total_W"}
    if (not isinstance(spec, dict) or not required <= spec.keys()
            or spec.keys()-required-{"max_abs_error_W"}):
        raise ValueError("absorption needs frame, source, axes, flux_W_m2 and total_W")
    if (spec["frame"] != frame or not isinstance(spec["source"], str)
            or not spec["source"].strip()):
        raise ValueError("absorption needs the grid frame and a nonempty source")
    canonical = "xyz".replace(face[0], "")
    axes = spec["axes"]
    if axes not in (canonical, canonical[::-1]):
        raise ValueError(f"absorption axes for {face} must be {canonical} or {canonical[::-1]}")
    image = np.asarray(spec["flux_W_m2"], float)
    size = tuple(shape["xyz".index(axis)] for axis in axes)
    if image.shape == size:
        image = image[None, ...]
    elif times is None or image.shape != (len(times)-1, *size):
        raise ValueError(f"absorption needs a {size} map or one such map per interval")
    if not np.isfinite(image).all() or np.any(image < 0):
        raise ValueError("absorbed flux must be finite and nonnegative")
    if axes != canonical:
        image = image.swapaxes(1, 2)
    # Flatten in the same order as the plane extracted by thermal._grid.
    power = area*image.reshape(len(image), -1)
    if not np.isfinite(power).all():
        raise ValueError("absorbed patch powers exceed finite range")
    declared = np.asarray(spec["total_W"], float)
    if declared.ndim == 0:
        declared = np.full(len(power), declared)
    if declared.shape != (len(power),) or not np.isfinite(declared).all() or np.any(declared < 0):
        raise ValueError("use a nonnegative total_W or one per supplied map")
    total = np.array([fsum(row) for row in power])
    mismatch = total-declared
    if "max_abs_error_W" in spec:
        limit = spec["max_abs_error_W"]
        if type(limit) not in (int, float) or not np.isfinite(limit) or limit < 0:
            raise ValueError("use a finite nonnegative max_abs_error_W")
        if np.any(abs(mismatch) > limit):
            raise ValueError(f"absorbed power mismatch on {face} exceeds max_abs_error_W")
    return power, dict(source=spec["source"], frame=frame, axes=axes,
                       integrated_W=total.tolist(), declared_W=declared.tolist(),
                       difference_W=mismatch.tolist())
