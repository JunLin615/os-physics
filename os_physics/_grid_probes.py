"""Rectangular volume probes on cell-centred Cartesian thermal grids."""
import numpy as np
from scipy.special import exprel, gammainc, xlogy


def _ramp(x):
    """One minus mean decay over a step, including very short records."""
    small = np.minimum(x, .001)
    series = small*(.5-small*(1/6-small*(1/24-small*(1/120-small/720))))
    return np.where(x < .001, series, 1-exprel(-x))


def _cascade(x, y):
    """Weights for lagged state, thermal state and new steady target."""
    # x and y are thermal and probe decay rates times dt. Use symmetry
    # of the step response and avoid differencing nearly equal rates.
    if np.isinf(y):
        return 0., np.exp(-x), -np.expm1(-x)
    a, d = np.minimum(x, y), abs(x-y)
    old = np.exp(-a)
    return (np.exp(-y), old*(y*exprel(-d)),
            gammainc(2, a)+a*old*_ramp(d))


def _cascade_mean(x, y):
    """Average cascade weights over one interval, including coincident rates."""
    if np.isinf(y):
        return 0., exprel(-x), _ramp(x)
    if y == 0:
        return 1., 0., 0.
    a, b = np.minimum(x, y), np.maximum(x, y)
    # Divided difference of exprel(-x) and exprel(-y), times b.
    scaled = gammainc(2, a)/a + np.exp(-a)*_ramp(b-a)
    target = _ramp(a)-(a/b)*scaled
    small = b < .1
    if np.any(small):
        # Integral of xy exp(-xs-yt) over s,t>=0, s+t<=u<=1.
        u, v = a[small], b[small]
        weight = np.full_like(u, 1/6)
        term = np.ones_like(u)
        coefficient = 1/6
        for n in range(1, 10):
            term = term*u+v**n
            coefficient /= -(n+3)
            weight += term*coefficient
        target = np.array(target)
        target[small] = u*v*weight
    return exprel(-y), (y/b)*scaled, target


def _positive_mean(a, b, c, memory, thermal, target):
    """Avoid a zero radius if a nonzero contribution vanishes by underflow."""
    value = a*memory+b*thermal+c*target
    if value == 0:
        # The three exact weights are nonnegative with unit sum.
        return max(memory, thermal, target)
    return float(value)


def _window_weights(rate, lag, offset, width):
    """Average a cascade over part of a constant-input segment."""
    a, b, c = _cascade_mean(width*rate, float(width)/lag)
    if offset == 0:
        return a, b, c
    x = offset*rate
    u, v, w = _cascade(x, float(offset)/lag)
    return a*u, a*v+b*np.exp(-x), a*w-b*np.expm1(-x)+c


def _chord_peak(z):
    """Maximum of 1 + u expm1(-z) - exp(-uz), 0 <= u <= 1."""
    q = exprel(-z)
    r = _ramp(z)
    # 1-q + q log(q) = sum r^n / (n(n-1)), n >= 2.
    # For small r majorize n >= 6 by a geometric tail.
    v = np.minimum(r, .001)
    series = v*v*(.5+v*(1/6+v*(1/12+v*(1/20+v/(30*(1-v))))))
    return np.where(r < .001, np.minimum(series, 1.), r+xlogy(q, q))


def _hold(previous, level, duration, lag, *, mean=False):
    """Filter a signed pair of constant bounds, including earlier history."""
    z = float(duration)/lag
    if mean:
        return exprel(-z)*previous+_ramp(z)*level
    return np.exp(-z)*previous-np.expm1(-z)*level


def _discrete(shape, spacing, fixed, reverse, weights, conductivity):
    """Full cell-centred finite-volume spectrum, x fastest."""
    from scipy.fft import dct, dst

    def transform(values):
        field = values.reshape(shape, order="F")
        if reverse:
            field = np.flip(field, axis=fixed)
        for axis in range(3):
            if axis == fixed:
                field = dst(field, type=4, axis=axis, norm="ortho")
            else:
                field = dct(field, type=2, axis=axis, norm="ortho")
        return field

    observer = transform(weights)
    stiffness = np.zeros(shape)
    for axis, (n, d) in enumerate(zip(shape, spacing)):
        wave = np.pi*(np.arange(n)+(.5 if axis == fixed else 0.))/n
        np.moveaxis(stiffness, axis, -1)[:] += conductivity*(2*np.sin(wave/2)/d)**2

    def project(power):
        return observer*transform(power)/stiffness, 0.

    return stiffness, project


def _series(grid, geometry, limits, counts, result, extra_power_W, lag, initial, windows,
            grid_weights=None, audit_sums=None):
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
    if grid_weights is not None:
        stiffness, project = _discrete(shape, geometry["spacing_m"], fixed, face[1] == "+",
                                       grid_weights, k[0])
        row = dict(modes_xyz=list(shape), fixed_face=face)
        # All modes are retained, so the omitted contribution is identically
        # zero. Use the lowest decay rate for the shared zero-tail recurrence.
        return _evaluate(grid, geometry, result, extra_power_W, lag, initial, windows,
                         bath, source, row, stiffness, project, stiffness.min(), audit_sums)

    # An insulated cosine direction contributes only its constant mode
    # when either the source history or the box spans it uniformly.
    def uniform(values, axis):
        field = np.asarray(values, float).reshape(shape, order="F")
        return np.all(field == np.take(field, [0], axis=axis))

    reduced = {}
    jumps = []
    matrices = []
    waves, omitted, fraction = [], [], 1.
    for axis, (n, d, m, (lo, hi)) in enumerate(zip(shape, geometry["spacing_m"], counts, limits)):
        if axis != fixed:
            if lo == 0 and hi == n:
                reduced["xyz"[axis]] = "probe"
            elif uniform(source, axis) and (extra_power_W is None or all(
                    uniform(v, axis) for v in extra_power_W)):
                reduced["xyz"[axis]] = "source"
            if "xyz"[axis] in reduced:
                matrices.append(np.full((1, n), 1/n))
                waves.append(np.zeros(1))
                continue
        # Probe endpoints are in cell units from the lower corner.
        if axis == fixed and face[1] == "+":
            lo, hi = n-hi, n-lo
        # Tail of squared Fourier coefficients from integration by parts.
        # A boundary term survives only at the fixed-temperature end.
        delta = .5 if axis == fixed else 0.
        factor = 2/(np.pi**2*(m+delta-.5))
        edges = int(lo > 0 or axis == fixed)+int(hi < n)
        jumps.append((axis, factor, edges/np.sqrt((hi-lo)/n)))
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
        # Partition omitted products by the first axis outside the box.
        # Bound both high-pass norms on each piece; also keep the original
        # global Cauchy bound. Use a common cutoff for transient propagation.
        rms = np.linalg.norm(power)/np.sqrt(source.size)
        bound = 0.
        for axis, factor, sensor in jumps:
            variation = np.abs(np.diff(rhs, axis=axis)).sum(axis=axis)
            if axis == fixed:
                variation += np.abs(np.take(rhs, 0, axis=axis))
            tv = np.linalg.norm(variation)/np.sqrt(variation.size)
            bound += min(rms, np.sqrt(factor)*tv)*min(1., np.sqrt(factor)*sensor)
        for axis, mat in enumerate(matrices):
            rhs = np.moveaxis(np.tensordot(mat, rhs, axes=(1, axis)), 0, axis)
        tail = min(rms, bound)/np.sqrt(fraction)/cutoff
        return rhs/stiffness, float(tail)

    row = dict(modes_xyz=list(counts), fixed_face=face,
               effective_modes_xyz=[len(w) for w in waves], reduced_axes=reduced,
               omitted_lower_per_m2=float(min(omitted)))
    return _evaluate(grid, geometry, result, extra_power_W, lag, initial, windows,
                     bath, source, row, stiffness, project, cutoff)


def _evaluate(grid, geometry, result, extra_power_W, lag, initial, windows,
              bath, source, row, stiffness, project, cutoff, audit_sums=None):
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
        if audit_sums is not None:
            memory_bounds = np.zeros(2)
        if lag is not None:
            indicated = np.zeros_like(stiffness)
            lag_tail = 0.
            if windows:
                row["windows"] = [dict(start_s=l, end_s=r, mean_rise_K=0., radius_K=0.)
                                  for l, r in windows]
            memory = (bath if initial is None else initial)-bath
            row.update(indicated_rise_K=[memory], indicated_radius_K=[0.],
                       interval_mean_rise_K=[], interval_mean_radius_K=[])
        if extra_power_W is None:
            target, radius = project(source)
        for i, dt in enumerate(np.diff(result["times_s"])):
            if extra_power_W is not None:
                target, radius = project(source+np.asarray(extra_power_W[i], float)/volume)
            # Exponential propagation on each constant-source interval.
            # Each earlier omitted contribution decays at least at cutoff/c.
            phase = -dt/cap.flat[0]
            if lag is not None:
                y = float(dt)/lag
                a, b, c = _cascade_mean(-phase*stiffness, y)
                mean = a*(indicated.sum()+memory)+(b*modes+c*target).sum()
                row["interval_mean_rise_K"].append(float(mean))
                a, b, c = _cascade_mean(-phase*cutoff, y)
                row["interval_mean_radius_K"].append(_positive_mean(a, b, c, lag_tail, tail, radius))
                if audit_sums is not None:
                    # True modal chord minus trajectory = signed transient
                    # amplitude times a nonnegative unit exponential gap.
                    signed = (modes-target)*_chord_peak(-phase*stiffness)
                    bounds = np.array([signed.clip(max=0).sum(), signed.clip(min=0).sum()])
                for j, window in enumerate(row.get("windows", [])):
                    start, end = window["start_s"], window["end_s"]
                    left, right = result["times_s"][i:i+2]
                    lo, hi = max(left, start), min(right, end)
                    if lo >= hi:
                        continue
                    weight = (hi-lo)/(end-start)
                    a, b, c = _window_weights(stiffness/cap.flat[0], lag, lo-left, hi-lo)
                    driven = (b*modes+c*target).sum()
                    value = a*(indicated.sum()+memory)+driven
                    if audit_sums is not None:
                        audit_sums[j, 0] += weight*(a*indicated.sum()+driven)
                        entry = _hold(memory_bounds, bounds, lo-left, lag)
                        audit_sums[j, 1:] += weight*_hold(entry, bounds, hi-lo, lag, mean=True)
                    window["mean_rise_K"] += float(weight*value)
                    a, b, c = _window_weights(cutoff/cap.flat[0], lag, lo-left, hi-lo)
                    window["radius_K"] += float(weight*_positive_mean(a, b, c, lag_tail, tail, radius))
                if audit_sums is not None:
                    memory_bounds = _hold(memory_bounds, bounds, dt, lag)
                memory *= np.exp(-y)
                a, b, c = _cascade(-phase*stiffness, y)
                indicated = a*indicated+b*modes+c*target
                # Convolution with the nonnegative probe kernel preserves
                # monotonicity of the decay and source bounds in eigenvalue.
                a, b, c = _cascade(-phase*cutoff, y)
                lag_tail = _positive_mean(max(a, np.exp(-500.)), max(b, np.exp(-500.)),
                                          c, lag_tail, tail, radius)
                row["indicated_rise_K"].append(float(indicated.sum()+memory))
                row["indicated_radius_K"].append(float(lag_tail))
            modes = np.exp(phase*stiffness)*modes-np.expm1(phase*stiffness)*target
            tail = float(np.exp(max(-500., phase*cutoff))*tail-np.expm1(phase*cutoff)*radius)
            rises.append(float(modes.sum()))
            radii.append(tail)
        row.update(history_rise_K=rises, history_radius_K=radii)
    rise = float(modes.sum())
    return dict(row, rise_K=rise, temperature_K=float(bath+rise), truncation_radius_K=tail)


def _sampling_audit(row, times, lag, windows, audit_sums, bath):
    """Separate error of the saved temperatures from interpolating exact grid saves."""
    from .thermometer import _integrate

    grid = row["grid_modal"]
    exact = np.asarray(grid["history_rise_K"])
    deviations = np.asarray(row["history_K"])-bath-exact

    def filter_zero(history):
        return np.array([w["mean_K"] for w in _integrate(
            np.asarray(times), history, lag, windows, 0., "grid")["windows"]])

    # Both readouts start at the same indication. Cancel its entire
    # exponential contribution before any subtraction of window means.
    interpolation = filter_zero(exact)-audit_sums[:, 0]
    saves = filter_zero(deviations)
    absolute = filter_zero(abs(deviations))
    rows = []
    for i, (start, end) in enumerate(windows):
        total = saves[i]+interpolation[i]
        displayed = row["windows"][i]["mean_K"]-bath-grid["windows"][i]["mean_rise_K"]
        rows.append(dict(start_s=start, end_s=end, save_error_K=float(saves[i]),
                         save_absolute_bound_K=float(absolute[i]),
                         interpolation_error_K=float(interpolation[i]),
                         interpolation_bounds_K=audit_sums[i, 1:].tolist(),
                         total_error_K=float(total), closure_K=float(displayed-total)))
    return dict(save_deviations_K=deviations.tolist(), windows=rows)


def observe(grid, result, probes, series_allowed, extra_power_W):
    if not isinstance(probes, dict) or not probes:
        raise ValueError("grid_probes needs named rectangular volumes")
    geometry = result["grid"]
    shape = geometry["shape"]
    output = {}
    options = {"modes_xyz", "lag_s", "initial_indicated_K", "windows_s", "grid_modal", "sampling_audit"}
    for name, box in probes.items():
        if (not isinstance(name, str) or not name.strip() or not isinstance(box, dict)
                or set(box)-options != {"frame", "low_m", "high_m"}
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
        windows = box.get("windows_s")
        if "windows_s" in box and ("lag_s" not in box or not isinstance(windows, list)
                or not windows or any(not isinstance(pair, list) or len(pair) != 2
                    or any(type(v) not in (float, int) for v in pair) for pair in windows)):
            raise ValueError("windows_s requires lag_s and pairs of times")
        lag = box.get("lag_s")
        initial = box.get("initial_indicated_K")
        if "initial_indicated_K" in box and ("lag_s" not in box or
                type(initial) not in (int, float) or not 0 <= initial < np.inf):
            raise ValueError("initial_indicated_K requires lag_s and finite nonnegative kelvin")
        if "lag_s" in box:
            if ("history_K" not in row or type(lag) not in (float, int) or not 0 < lag < np.inf):
                raise ValueError("lag_s requires a transient and positive finite time constant")
            history = row["history_K"]
            if initial is None:
                initial = history[0]
            from .thermometer import _integrate, _segment
            times = np.asarray(result["times_s"])
            signals, means = [initial], []
            for i, dt in enumerate(np.diff(times)):
                end, mean = _segment(signals[-1], history[i], history[i+1], dt, lag)
                signals.append(float(end))
                means.append(float(mean))
            row.update(lag_s=lag, indicated_K=signals, interval_mean_K=means)
            if windows:
                if any(not times[0] <= l < r <= times[-1] for l, r in windows):
                    raise ValueError("windows_s must lie within the history and have positive width")
                row["windows"] = _integrate(times, np.asarray(history), lag, windows,
                                            initial, "grid")["windows"]
        modal = box.get("grid_modal", False)
        if type(modal) is not bool:
            raise ValueError("grid_modal must be boolean")
        audit = box.get("sampling_audit", False)
        if type(audit) is not bool or (audit and not (modal and windows)):
            raise ValueError("sampling_audit requires boolean, grid_modal and windows_s")
        if (modal or "modes_xyz" in box) and not series_allowed:
            raise ValueError("series requires only grid generation, interval powers and face data")
        if modal:
            audit_sums = np.zeros((len(windows), 3)) if audit else None
            row["grid_modal"] = _series(grid, geometry, limits.T, shape, result, extra_power_W,
                                        lag, box.get("initial_indicated_K"), windows, weights, audit_sums)
            if audit:
                bath = next(iter(grid["faces"].values()))["temperature_K"]
                row["grid_modal"]["sampling_audit"] = _sampling_audit(
                    row, result["times_s"], lag, windows, audit_sums, bath)
        if "modes_xyz" in box:
            row["series"] = _series(grid, geometry, limits.T, box["modes_xyz"], result,
                                    extra_power_W, lag, box.get("initial_indicated_K"), windows)
        output[name] = row
    return output
