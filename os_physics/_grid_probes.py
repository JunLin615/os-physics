"""Rectangular volume probes on cell-centred Cartesian thermal grids."""
import numpy as np


def _series(grid, geometry, limits, counts, result, extra_power_W):
    """Mixed-boundary box means for uniform k and constant generation per cell."""
    faces = grid.get("faces", {})
    if (not isinstance(counts, (list, tuple)) or len(counts) != 3
            or any(type(c) is not int or c <= 0 for c in counts)):
        raise ValueError("modes_xyz requires three positive integers")
    if (len(faces) != 1 or set(next(iter(faces.values()))) != {"temperature_K"}
            or grid.get("contacts")):
        raise ValueError("series needs one fixed-temperature face, no contacts, others insulated")
    face, = faces
    fixed = "xyz".index(face[0])
    shape = geometry["shape"]
    k = np.broadcast_to(np.asarray(grid["k_W_mK"], float), (np.prod(shape),))
    if not np.all(k == k[0]):
        raise ValueError("series needs constant conductivity")
    source = np.broadcast_to(np.asarray(grid.get("generation_W_m3", 0.), float), k.shape)
    bath = faces[face]["temperature_K"]
    if not np.isscalar(bath):
        raise ValueError("series needs a constant face temperature")
    matrices = []
    waves, omitted, fraction = [], [], 1.
    for axis, (n, d, m, (lo, hi)) in enumerate(zip(shape, geometry["spacing_m"], counts, limits)):
        # Probe endpoints are in cell units from the lower corner.
        if axis == fixed and face[1] == "+":
            lo, hi = n-hi, n-lo
        wave = np.pi*(np.arange(m+1)+(.5 if axis == fixed else 0.))/n
        omitted.append((wave[-1]/d)**2)
        wave = wave[:-1]
        waves.append((wave/d)**2)
        trig = np.sin if axis == fixed else np.cos
        # Product of normalized eigenfunction averages over source and detector.
        factors = 2*trig(wave*(lo+hi)/2)*np.sinc(wave*(hi-lo)/(2*np.pi))
        if axis != fixed:
            factors[0] = 1.
        mat = trig(np.outer(wave, np.arange(n)+.5))
        mat *= (factors*np.sinc(wave/(2*np.pi))/n)[:, None]
        matrices.append(mat)
        fraction *= (hi-lo)/n
    x, y, z = waves
    stiffness = k[0]*(x[:, None, None]+y[:, None]+z)
    cutoff = k[0]*min(omitted)

    def project(power):
        rhs = power.reshape(shape, order="F")
        if face[1] == "+":
            rhs = np.flip(rhs, axis=fixed)
        for axis, mat in enumerate(matrices):
            rhs = np.moveaxis(np.tensordot(mat, rhs, axes=(1, axis)), 0, axis)
        tail = np.linalg.norm(power)/np.sqrt(source.size*fraction)/cutoff
        return rhs/stiffness, float(tail)

    row = dict(modes_xyz=list(counts), fixed_face=face)
    if "times_s" not in result:
        modes, tail = project(source)
    else:
        cap = np.asarray(grid.get("capacity_J_m3K"), float)
        if (not np.all(np.asarray(result["history_K"][0]) == bath)
                or not np.all(cap == cap.flat[0]) or not cap.flat[0] > 0):
            raise ValueError("transient series needs uniform grid capacity and initial face temperature throughout")
        volume = np.prod(geometry["spacing_m"])
        modes = np.zeros_like(stiffness)
        tail = 0.
        rises, radii = [0.], [0.]
        if extra_power_W is None:
            target, radius = project(source)
        for i, dt in enumerate(np.diff(result["times_s"])):
            if extra_power_W is not None:
                target, radius = project(source+np.asarray(extra_power_W[i], float)/volume)
            # Exponential propagation on each constant-source interval.
            # Each earlier omitted contribution decays at least at cutoff/c.
            phase = -dt/cap.flat[0]
            modes = np.exp(phase*stiffness)*modes-np.expm1(phase*stiffness)*target
            tail = float(np.exp(max(-500., phase*cutoff))*tail-np.expm1(phase*cutoff)*radius)
            rises.append(float(modes.sum()))
            radii.append(tail)
        row.update(history_rise_K=rises, history_radius_K=radii)
    rise = float(modes.sum())
    return dict(row, rise_K=rise, temperature_K=float(bath+rise), truncation_radius_K=tail)


def observe(grid, result, probes, series_allowed, extra_power_W):
    if not isinstance(probes, dict) or not probes:
        raise ValueError("grid_probes needs named rectangular volumes")
    geometry = result["grid"]
    shape = geometry["shape"]
    output = {}
    for name, box in probes.items():
        if (not isinstance(name, str) or not name.strip() or not isinstance(box, dict)
                or set(box)-{"modes_xyz"} != {"frame", "low_m", "high_m"}
                or box["frame"] != geometry["frame"]):
            raise ValueError("specify named grid_probes with low_m, high_m and matching frame")
        ends = np.asarray([box["low_m"], box["high_m"]], float)
        if ends.shape != (2, 3) or not np.isfinite(ends).all():
            raise ValueError("probe endpoints need finite xyz triples")
        limits = (ends-geometry["origin_m"])/geometry["spacing_m"]
        lo, hi = limits
        if np.any(lo < -1e-12) or np.any(hi > np.array(shape)+1e-12):
            raise ValueError("probe outside grid")
        # A decimal origin and an aligned probe can differ by a few ulps.
        nearest = np.rint(limits)
        limits = np.where(abs(limits-nearest) <= 1e-12, nearest, limits)
        if np.any(limits[1]-limits[0] <= 1e-10):
            raise ValueError("unresolved probe width")
        axes = []
        for n, (a, b) in zip(shape, limits.T):
            i = np.arange(n)
            axes.append(np.maximum(0., np.minimum(i+1, b)-np.maximum(i, a))/(b-a))
        weights = np.einsum("i,j,k->kji", *axes).ravel()
        ids = np.flatnonzero(weights)
        w = weights[ids]
        row = dict(frame=box["frame"], low_m=ends[0].tolist(), high_m=ends[1].tolist(),
                   cells=ids.tolist(), weights=w.tolist(),
                   temperature_K=float(w @ np.asarray(result["temperature_K"])[ids]))
        if "history_K" in result:
            row["history_K"] = [float(w @ np.asarray(t)[ids]) for t in result["history_K"]]
        if "modes_xyz" in box:
            if not series_allowed:
                raise ValueError("series requires only grid generation, interval powers and face data")
            row["series"] = _series(grid, geometry, limits.T, box["modes_xyz"], result, extra_power_W)
        output[name] = row
    return output
