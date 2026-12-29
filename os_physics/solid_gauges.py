"""Evaluate planar instruments on static or base-driven solid histories."""
from collections import Counter
from itertools import combinations

import numpy as np

from . import solid
from .thermometer import _segment
from .patch_motion import solid_surface, strain, _statistics, _gauge_readout


def solve(*, structure, times_s, states, gauges, clock_pairs_s=None, pairs=None):
    """Run each load state once, preserving full fields and per-gauge coverage."""
    times = np.asarray(times_s, float)
    if (times.ndim != 1 or len(times) < 2 or len(states) != len(times)
            or not np.isfinite(times).all() or np.any(np.diff(times) <= 0)):
        raise ValueError("need increasing local times and one load state per time")
    if not isinstance(gauges, dict) or not gauges:
        raise ValueError("provide named gauges")
    variable = {"delta_K", "loads_N", "gravity_m_s2", "tractions", "prescribed_m"}
    snapshots = []
    for i, state in enumerate(states):
        if not isinstance(state, dict) or not state.keys() <= variable:
            raise ValueError(f"state {i} must contain only thermal or mechanical load inputs")
        try:
            snapshots.append(solid.solve(**dict(structure, **state)))
        except (ValueError, RuntimeError, ArithmeticError) as exc:
            raise type(exc)(f"state {i}: {exc}") from exc

    return _measure(structure, times, snapshots, gauges, clock_pairs_s, pairs)


def base_gauges(*, structure, times_s, source, base_m_s2, mass_per_s, stiffness_s,
                gauges, count=None, clock_pairs_s=None, pairs=None):
    """Sample relative motion from a linear tetrahedral base history."""
    from .base_response import history
    if not isinstance(gauges, dict) or not gauges:
        raise ValueError("provide named gauges")
    response = history(structure, source, times_s, base_m_s2, mass_per_s, stiffness_s, count)
    snapshots = [dict(frame=response["frame"], displacement_m=u) for u in response["relative_m"]]
    result = _measure(structure, np.asarray(times_s, float), snapshots, gauges, clock_pairs_s, pairs)
    del result["snapshots"]
    return dict(result, response=response)


def _measure(structure, times, snapshots, gauges, clock_pairs_s, pairs):
    counts = Counter(tuple(sorted(face)) for cell in structure["tetrahedra"]
                     for face in combinations(cell, 3))
    readings = {}
    for name, spec in gauges.items():
        try:
            options = dict(spec)
            faces = options.pop("triangles")
            data = solid_surface(frame=structure["frame"], nodes_m=structure["nodes_m"],
                                 triangles=faces, snapshots=snapshots)
            keys = {tuple(sorted(face)) for face in faces}
            if len(keys) != len(faces) or any(counts[key] != 1 for key in keys):
                raise ValueError("select distinct exterior tetrahedron faces")
            if {"mid_edges", "mid_displacement_m"} & options.keys():
                raise ValueError("midpoints come from the common solid")
            samples = options.pop("sample_times_s", None)
            offsets = options.pop("sample_offset_s", None)
            if offsets is not None and samples is None:
                raise ValueError("sample_offset_s requires sample_times_s")
            readings[name] = strain(**data, times_s=times.tolist(), clock_pairs_s=clock_pairs_s, **options)
            if samples is not None:
                start, end = options["window_s"]
                grid = np.asarray(samples)
                if (grid.ndim != 1 or not grid.size or grid.dtype.kind not in "iuf"
                        or not np.isfinite(grid).all() or np.any(np.diff(grid.astype(float)) <= 0)
                        or not start <= grid[0] <= grid[-1] <= end):
                    raise ValueError("need increasing finite sample_times_s within the shutter")
                grid = grid.astype(float)
                if offsets is not None:
                    bounds = np.asarray(offsets)
                    if (bounds.shape != (2,) or bounds.dtype.kind not in "iuf"
                            or not np.isfinite(bounds).all() or not bounds[0] <= 0 <= bounds[1]
                            or grid[0]+bounds[0] < start or grid[-1]+bounds[1] > end):
                        raise ValueError("sample_offset_s must bracket zero and stay inside the shutter")
                if "strain" in readings[name]:
                    readings[name]["samples"] = _samples(readings[name], grid)
                    if offsets is not None:
                        readings[name]["samples"]["offset_range"] = _offset_range(
                            readings[name], grid, bounds.astype(float))
        except (ValueError, KeyError, TypeError) as exc:
            raise ValueError(f"gauge {name}: {exc}") from exc
    result = dict(frame=structure["frame"], local_times_s=times.tolist(),
                  snapshots=snapshots, gauges=readings)
    if pairs is not None:
        if not isinstance(pairs, dict) or not pairs:
            raise ValueError("provide named gauge pairs")
        result["pairs"] = {name: _compare(readings, **spec) for name, spec in pairs.items()}
    return result


def _samples(record, grid):
    """Sample the continuous output without letting a trigger change filter state."""
    t, signal = np.asarray(record["times_s"]), np.asarray(record["strain"])
    raw = np.interp(grid, t, signal)
    indicated = raw
    if "readout" in record:
        response = record["readout"]
        tau = response["tau_s"]
        states = [response["initial_strain"]]
        for i, dt in enumerate(np.diff(t)):
            states.append(_segment(states[-1], signal[i], signal[i+1], dt, tau)[0])
        indices = np.searchsorted(t, grid, side="right")-1
        indicated = np.array([_segment(states[i], signal[i], value, at-t[i], tau)[0]
                              for i, at, value in zip(indices, grid, raw)])
    return dict(times_s=grid.tolist(), strain=raw.tolist(), indicated_strain=indicated.tolist(),
                mean_strain=float(raw.mean()), mean_indicated_strain=float(indicated.mean()))


def _offset_range(record, grid, bounds):
    """Extrema of a sampled mean under one common trigger shift per gauge."""
    lo, hi = bounds
    times = np.asarray(record["times_s"])
    # Between cuts every trigger remains on a single linear input segment.
    cuts = np.unique(np.concatenate(([lo, hi], *[
        times[(times > t+lo) & (times < t+hi)]-t for t in grid])))
    cuts = np.clip(cuts, lo, hi)
    tau = record.get("readout", {}).get("tau_s")

    def evaluate(offsets):
        # A wide search on a long record may have many more breaks than
        # triggers. Avoid materializing all shifted trigger trains together.
        size = max(1, 65536//len(grid))
        blocks = [evaluate_block(offsets[i:i+size]) for i in range(0, len(offsets), size)]
        return tuple(np.concatenate(parts) for parts in zip(*blocks))

    def evaluate_block(offsets):
        at = np.clip(grid + offsets[:, None], times[0], times[-1])
        samples = _samples(record, at.ravel())
        def means(key):
            return np.asarray(samples[key]).reshape(at.shape).mean(axis=1)
        return means("indicated_strain"), means("strain")

    values, inputs = evaluate(cuts)
    if tau:
        # The shifted mean obeys the same one-pole equation as each sample.
        # Its derivative is constant plus a single decaying exponential.
        gap = inputs-values
        crossing = np.flatnonzero(((gap[:-1] < 0) & (gap[1:] > 0)) |
                                  ((gap[:-1] > 0) & (gap[1:] < 0)))
        if crossing.size:
            slope = np.diff(inputs)[crossing]/np.diff(cuts)[crossing]
            # Roundoff near a flat input can mimic a derivative sign change.
            valid = ((gap[crossing] < 0) & (slope > 0)) | ((gap[crossing] > 0) & (slope < 0))
            crossing, slope = crossing[valid], slope[valid]
            turns = cuts[crossing]+tau*np.log1p(-gap[crossing]/slope/tau)
            turns = np.clip(turns, cuts[crossing], cuts[crossing+1])
            if turns.size:
                values = np.r_[values, evaluate(turns)[0]]
            cuts = np.r_[cuts, turns]
    return {key: dict(offset_s=float(cuts[i]), indicated_strain=float(values[i]))
            for key, i in (("min", values.argmin()), ("max", values.argmax()))}


def _compare(readings, *, reference, sensor):
    if reference not in readings or sensor not in readings or reference == sensor:
        raise ValueError("choose two distinct named gauges")
    a, b = readings[reference], readings[sensor]
    row = dict(reference=reference, sensor=sensor)
    missing = [key for key in (reference, sensor) if "strain" not in readings[key]]
    if missing:
        return dict(row, status="missing_strain", missing=missing)
    t, w = np.asarray(b["times_s"]), b["window_s"]
    strain_a, strain_b = np.asarray(a["strain"]), np.asarray(b["strain"])
    sync, spread = _statistics(t, w, (strain_b-strain_a)[:, None])
    raw = b["mean_strain"]-a["mean_strain"]
    output = b.get("readout", b)["mean_strain"]-a.get("readout", a)["mean_strain"]
    # Reintegrate the reference over the sensor's shutter with its own lag.
    if "readout" in a:
        response = a["readout"]
        mean_a = _gauge_readout(t, strain_a, w, tau_s=response["tau_s"],
                               initial_strain=response["initial_strain"])["mean_strain"]
    else:
        mean_a = _statistics(t, w, strain_a[:, None])[0][0]
    synced_output = b.get("readout", b)["mean_strain"]-mean_a
    row.update(status="ok", simultaneous_strain=sync[0], simultaneous_std=spread[0],
               raw_strain=raw, indicated_strain=output, simultaneous_indicated_strain=synced_output,
               shutter_effect=raw-sync[0], response_effect=synced_output-sync[0],
               interaction=(output-raw)-(synced_output-sync[0]))
    if "samples" in a and "samples" in b:
        first, second = a["samples"], b["samples"]
        matched = _samples(a, np.asarray(second["times_s"]))
        delta = np.subtract(second["indicated_strain"], matched["indicated_strain"])
        measured = second["mean_indicated_strain"]-first["mean_indicated_strain"]
        row["sampled"] = dict(
            indicated_strain=measured, sampling_effect=measured-output,
            simultaneous_times_s=second["times_s"], simultaneous_difference=delta.tolist(),
            simultaneous_indicated_strain=float(delta.mean()), simultaneous_std=float(delta.std()),
            timing_effect=float(measured-delta.mean()))
        if "offset_range" in first or "offset_range" in second:
            def extreme(samples, key):
                if "offset_range" in samples:
                    return samples["offset_range"][key]["indicated_strain"]
                return samples["mean_indicated_strain"]
            row["sampled"]["independent_offset_range"] = {
                key: extreme(second, key)-extreme(first, other)
                for key, other in (("min", "max"), ("max", "min"))}
    if any(r.get("pose", {}).get("status") != "ok" for r in (a,b)):
        return dict(row, pose=None)
    ref, probe = a["pose"], b["pose"]
    arm = np.subtract(probe["centroid_m"], ref["centroid_m"])
    transport = np.cross(ref["rotation_rad"], arm)
    delta = np.subtract(probe["translation_m"], ref["translation_m"])-transport
    rotation = np.subtract(probe["rotation_rad"], ref["rotation_rad"])
    mean, std = _statistics(t, w, np.column_stack((delta, rotation)))
    offset = np.subtract(probe["mean_m"], ref["mean_m"])-np.cross(ref["mean_rad"], arm)
    row["pose"] = dict(mean_m=offset.tolist(), mean_rad=np.subtract(
        probe["mean_rad"], ref["mean_rad"]).tolist(), simultaneous_m=mean[:3],
        simultaneous_rad=mean[3:], simultaneous_std_m=std[:3], simultaneous_std_rad=std[3:])
    return row
