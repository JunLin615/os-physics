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


def base_gauges(*, structure, times_s, source, base_m_s2=None, mass_per_s, stiffness_s,
                acceleration_logs=None,
                gauges, count=None, clock_pairs_s=None, pairs=None):
    """Sample relative motion from a linear tetrahedral base history."""
    from .base_response import history
    if not isinstance(gauges, dict) or not gauges:
        raise ValueError("provide named gauges")
    response = history(structure, source, times_s, base_m_s2, mass_per_s, stiffness_s, count,
                       acceleration_logs=acceleration_logs)
    snapshots = [dict(frame=response["frame"], displacement_m=u) for u in response["relative_m"]]
    result = _measure(structure, np.asarray(response["times_s"]), snapshots, gauges, clock_pairs_s, pairs)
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


def _breaks(record, grid, bounds):
    lo, hi = bounds
    times = np.asarray(record["times_s"])
    # Between cuts every trigger remains on a single linear input segment.
    cuts = np.unique(np.concatenate(([lo, hi], *[
        times[(times > t+lo) & (times < t+hi)]-t for t in grid])))
    return np.unique(np.clip(cuts, lo, hi))


def _shifted(record, grid, offsets):
    times = np.asarray(record["times_s"])

    def evaluate_block(offsets):
        at = np.clip(grid + offsets[:, None], times[0], times[-1])
        samples = _samples(record, at.ravel())
        def means(key):
            return np.asarray(samples[key]).reshape(at.shape).mean(axis=1)
        return means("indicated_strain"), means("strain")

    # A wide search on a long record may have many more breaks than
    # triggers. Avoid materializing all shifted trigger trains together.
    size = max(1, 65536//len(grid))
    blocks = [evaluate_block(offsets[i:i+size]) for i in range(0, len(offsets), size)]
    return tuple(np.concatenate(parts) for parts in zip(*blocks))


def _offset_range(record, grid, bounds):
    """Extrema of a sampled mean under one common trigger shift per gauge."""
    cuts = _breaks(record, grid, bounds)
    tau = record.get("readout", {}).get("tau_s")
    values, inputs = _shifted(record, grid, cuts)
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
                values = np.r_[values, _shifted(record, grid, turns)[0]]
            cuts = np.r_[cuts, turns]
    return {key: dict(offset_s=float(cuts[i]), indicated_strain=float(values[i]))
            for key, i in (("min", values.argmin()), ("max", values.argmax()))}


def _shared_range(a, b, bounds):
    """Extrema when both trigger trains move by the same number of seconds."""
    from math import exp, log
    from scipy.optimize import brentq

    grids = [np.asarray(r["samples"]["times_s"]) for r in (a,b)]
    bounds = np.asarray(bounds)
    if (bounds.shape != (2,) or bounds.dtype.kind not in "iuf" or not np.isfinite(bounds).all()
            or not bounds[0] <= 0 <= bounds[1] or any(
                t[0]+bounds[0] < r["window_s"][0] or t[-1]+bounds[1] > r["window_s"][1]
                for r,t in zip((a,b), grids))):
        raise ValueError("shared_offset_s must bracket zero and stay inside both shutters")
    cuts = np.union1d(*[_breaks(r,t,bounds) for r,t in zip((a,b), grids)])
    signals = [_shifted(r,t,cuts) for r,t in zip((a,b), grids)]
    values = signals[1][0]-signals[0][0]
    turns = []
    for i, width in enumerate(np.diff(cuts)):
        # The derivative is constant plus up to two exponentials. Its own
        # derivative has at most one isolated zero on each smooth piece.
        constant, terms = 0., {}
        for sign, record, (output, raw) in zip((-1,1), (a,b), signals):
            slope = (raw[i+1]-raw[i])/width
            constant += sign*slope
            tau = record.get("readout", {}).get("tau_s")
            if tau:
                amplitude = (raw[i]-output[i])/tau-slope
                terms[tau] = terms.get(tau, 0.)+sign*amplitude

        def derivative(x):
            return constant+sum(c*exp(-x/tau) for tau,c in terms.items())

        split = [0., width]
        if len(terms) == 2:
            (ta, ca), (tb, cb) = sorted(terms.items())
            if ca and cb and (ca > 0) != (cb > 0):
                ratio = log(abs(ca))-log(ta)-log(abs(cb))+log(tb)
                zero = ratio*ta*(tb/(tb-ta))
                if 0 < zero < width:
                    split.insert(1, zero)
                    turns.append(cuts[i]+zero)
        for left, right in zip(split, split[1:]):
            if (derivative(left) > 0) != (derivative(right) > 0):
                turns.append(cuts[i]+brentq(derivative, left, right, xtol=max(1e-14*width, 5e-324)))
    if turns:
        extra = np.asarray(turns)
        values = np.r_[values, _shifted(b, grids[1], extra)[0]-_shifted(a, grids[0], extra)[0]]
        cuts = np.r_[cuts, extra]
    return {key: dict(offset_s=float(cuts[i]), indicated_strain=float(values[i]))
            for key, i in (("min", values.argmin()), ("max", values.argmax()))}


def _rate_range(a, b, *, anchor_s, rate_ppm, panels=64, offset_s=None):
    """Enclose paired sample means with one constant fractional time-scale error."""
    bounds = np.asarray(rate_ppm)
    if (bounds.shape != (2,) or bounds.dtype.kind not in "iuf"
            or not np.isfinite(bounds).all() or not -1e6 < bounds[0] <= 0 <= bounds[1]
            or type(anchor_s) not in (int, float) or not np.isfinite(anchor_s)
            or type(panels) is not int or panels < 1):
        raise ValueError("need finite anchor_s, positive panels and monotone rate_ppm bracketing zero")
    cuts = [np.linspace(*bounds, panels+1), [0.]]
    trains = []
    curvature = raw_slope = 0.
    for record in (a, b):
        grid = np.asarray(record["samples"]["times_s"])
        arm = (grid-anchor_s)*1e-6
        trains.append((record, grid, arm))
        start, end = record["window_s"]
        shifted = grid+bounds[:, None]*arm
        if not np.all((start <= shifted) & (shifted <= end)):
            raise ValueError("shared_rate must keep triggers inside both shutters")
        t = np.asarray(record["times_s"])
        if "readout" not in record:
            if offset_s is not None:
                # A moving offset changes the rate at which a trigger crosses
                # a knot. Bound the full raw trace by its Lipschitz constant.
                raw_slope += np.max(abs(np.diff(record["strain"])/np.diff(t)))*np.mean(abs(arm))
                continue
            # Raw traces have slope jumps. Include every accessible corner,
            # even if the anchor is later than a trigger.
            for at, slope in zip(grid, arm):
                if slope:
                    rates = (t-at)/slope
                    cuts.append(rates[(bounds[0] < rates) & (rates < bounds[1])])
        else:
            # Filter output is C1. On each segment its second derivative
            # decays exponentially from the right-hand value at the knot.
            tau = record["readout"]["tau_s"]
            x = np.asarray(record["strain"])
            y = _samples(record, t)["indicated_strain"]
            second = (np.diff(x)/np.diff(t)-(x[:-1]-y[:-1])/tau)/tau
            curvature += np.max(abs(second))*np.mean(arm**2)

    rates = np.unique(np.concatenate(cuts))
    if offset_s is not None:
        witnesses = {}
        for rate in rates:
            shifted = [dict(record, samples=dict(times_s=grid+rate*arm))
                       for record, grid, arm in trains]
            extrema = _shared_range(*shifted, offset_s)
            for key, sign in (("min", -1), ("max", 1)):
                value = extrema[key]["indicated_strain"]
                if key not in witnesses or sign*(value-witnesses[key]["indicated_strain"]) > 0:
                    witnesses[key] = dict(extrema[key], rate_ppm=float(rate))
        # Interpolate in rate at each fixed offset. Extremizing over
        # offsets at the grid rates then covers the entire rectangle.
        step = np.max(np.diff(rates), initial=0.)
        error = float(curvature*step**2/8 + raw_slope*step/2)
        enclosure = [witnesses["min"]["indicated_strain"]-error,
                     witnesses["max"]["indicated_strain"]+error]
        if not np.isfinite(enclosure).all():
            raise ValueError("shared_rate outside numerical range")
        return dict(anchor_s=anchor_s, rate_ppm=bounds.tolist(), evaluations=len(rates),
                    offset_s=list(offset_s), interpolation_bound=error,
                    enclosure=enclosure, witnesses=witnesses)
    difference = np.zeros_like(rates)
    for sign, (record, grid, arm) in zip((-1, 1), trains):
        block = max(1, 65536//len(grid))
        for i in range(0, len(rates), block):
            at = grid+rates[i:i+block, None]*arm
            values = _samples(record, at.ravel())["indicated_strain"]
            difference[i:i+block] += sign*np.asarray(values).reshape(at.shape).mean(axis=1)
    error = float(curvature*np.max(np.diff(rates), initial=0.)**2/8)
    if not np.isfinite(error) or not np.isfinite(difference).all():
        raise ValueError("shared_rate outside numerical range")
    return dict(anchor_s=anchor_s, rate_ppm=bounds.tolist(), evaluations=len(rates),
                interpolation_bound=error,
                enclosure=[float(difference.min()-error), float(difference.max()+error)],
                witnesses={key: dict(rate_ppm=float(rates[i]), indicated_strain=float(difference[i]))
                           for key, i in (("min", difference.argmin()), ("max", difference.argmax()))})


def _segmented_range(a, b, *, anchor_s, cuts_s, rates_ppm, offset_s=(0., 0.), panels=32):
    """Affine bounds in independent segment rates at each common offset."""
    cuts = np.asarray(cuts_s)
    rates = np.asarray(rates_ppm)
    offset = np.asarray(offset_s)
    if (type(anchor_s) not in (int, float) or not np.isfinite(anchor_s)
            or type(panels) is not int or panels < 1
            or cuts.ndim != 1 or rates.shape != (cuts.size+1, 2) or offset.shape != (2,)
            or any(x.dtype.kind not in "iuf" or not np.isfinite(x).all()
                   for x in (rates, cuts, offset))
            or np.any(np.diff(cuts.astype(float)) <= 0)
            or not offset[0] <= 0 <= offset[1]
            or np.any(rates[:, 0] <= -1e6) or np.any(rates[:, 0] > 0)
            or np.any(rates[:, 1] < 0)):
        raise ValueError("need increasing cuts, monotone segment rates and offsets bracketing zero")
    lo, hi = np.r_[-np.inf, cuts], np.r_[cuts, np.inf]
    offsets = np.unique(np.r_[np.linspace(*offset, panels+1), 0.])
    step = np.max(np.diff(offsets), initial=0.)
    center = np.zeros(len(offsets))
    gradient = np.zeros((len(offsets), len(rates)))
    error = 0.
    trains = []
    for sign, record in ((-1, a), (1, b)):
        grid = np.asarray(record["samples"]["times_s"])
        # Signed overlap of the trigger's arm from the anchor with each interval.
        arms = (np.clip(grid[:, None], lo, hi)-np.clip(anchor_s, lo, hi))*1e-6
        times = grid+offsets[:, None]
        shifts = arms[:, :, None]*rates
        early = shifts.min(axis=2).sum(axis=1)
        late = shifts.max(axis=2).sum(axis=1)
        start, end = record["window_s"]
        if not (np.all(times[0]+early >= start) and np.all(times[-1]+late <= end)):
            raise ValueError("segmented clock leaves shutter")
        trains.append((sign, record, grid, arms))
        samples = _samples(record, times.ravel())
        y = np.asarray(samples["indicated_strain"]).reshape(times.shape)
        center += sign*y.mean(axis=1)
        t, x = np.asarray(record["times_s"]), np.asarray(record["strain"])
        slopes = np.diff(x)/np.diff(t)
        radius = np.maximum(-early, late)
        if "readout" in record:
            tau = record["readout"]["tau_s"]
            slope = (np.asarray(samples["strain"]).reshape(times.shape)-y)/tau
            states = np.asarray(_samples(record, t)["indicated_strain"])
            curvature = np.max(abs(slopes-(x[:-1]-states[:-1])/tau))/tau
            error += curvature*(np.mean(radius**2)/2 + step**2/8)
        else:
            # Use a secant across each trigger's accessible interval. The
            # residual about the nominal sample peaks at endpoints or knots.
            slope = np.zeros_like(times)
            residual = np.zeros_like(times)
            for j, (left, right) in enumerate(zip(early, late)):
                if left == right:
                    continue
                for i, at in enumerate(times[:, j]):
                    l, r = at+left, at+right
                    sites = np.r_[l, t[(t > l) & (t < r)], r]
                    values = np.interp(sites, t, x)
                    slope[i, j] = (values[-1]-values[0])/(right-left)
                    residual[i, j] = max(abs(values-y[i,j]-slope[i,j]*(sites-at)))
            error += residual.mean(axis=1).max()+np.max(abs(slopes))*step/2
        gradient += sign*(slope @ arms)/len(grid)

    witnesses, enclosure = {}, []
    for sign, label in ((-1, "min"), (1, "max")):
        corners = np.where(sign*gradient > 0, rates[:, 1], rates[:, 0])
        predicted = center+(gradient*corners).sum(axis=1)
        i = np.argmax(sign*predicted)
        enclosure.append(float(predicted[i]+sign*error))
        actual = sum(s*_samples(record, grid+offsets[i]+arms @ corners[i])["mean_indicated_strain"]
                     for s, record, grid, arms in trains)
        witnesses[label] = dict(offset_s=float(offsets[i]), rates_ppm=corners[i].tolist(),
                                indicated_strain=actual)
    if not np.isfinite(enclosure).all():
        raise ValueError("segmented clock outside numerical range")
    return dict(anchor_s=anchor_s, cuts_s=cuts.tolist(), rates_ppm=rates.tolist(),
                offset_s=offset.tolist(), evaluations=len(offsets), bound=float(error),
                enclosure=enclosure, witnesses=witnesses)


def _compare(readings, *, reference, sensor, shared_offset_s=None, shared_rate=None,
             shared_segments=None):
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
    if shared_offset_s is not None:
        if "sampled" not in row:
            raise ValueError("shared_offset_s requires both trigger trains")
        row["sampled"]["shared_offset_range"] = _shared_range(a, b, shared_offset_s)
    if shared_rate is not None:
        if "sampled" not in row or not isinstance(shared_rate, dict):
            raise ValueError("shared_rate requires both trigger trains and a rate specification")
        row["sampled"]["shared_rate_range"] = _rate_range(a, b, **shared_rate)
    if shared_segments is not None:
        if "sampled" not in row or not isinstance(shared_segments, dict):
            raise ValueError("shared_segments requires trigger trains and a clock specification")
        row["sampled"]["shared_segment_range"] = _segmented_range(a, b, **shared_segments)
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
