"""Dense linear heat conduction under localized, instantaneous energy inputs."""
import numpy as np
from scipy.linalg import eigh


def _array(data, shape, label):
    values = np.asarray(data)
    if (values.shape != shape or values.dtype.kind not in "fiu"
            or not np.isfinite(values).all()):
        raise ValueError(f"expected finite real {label} of shape {shape}")
    return values.astype(float)


def _symmetric(data, n, label):
    a = _array(data, (n, n), label)
    if not np.allclose(a, a.T, rtol=0., atol=32*np.finfo(float).eps*np.max(abs(a))):
        raise ValueError(f"{label} must be symmetric")
    return .5*a+.5*a.T


def advance(capacity_J_K, conductance_W_K, initial_rise_K, duration_s,
            offsets_s, impulses_J):
    """Return final rise, time integral of rise, and nodal heat defects.

    Offsets are relative to the start of this constant-operator segment.
    The end includes impulses at duration_s. Each impulse is counted once.
    """
    return _evolve(capacity_J_K, conductance_W_K, initial_rise_K, duration_s,
                   offsets_s, impulses_J)[0]


def advance_insulated(capacity_J_K, conductance_W_K, initial_rise_K, duration_s,
                      offsets_s, impulses_J):
    """Advance a known insulated network with a separate uniform temperature.

    This projects the conduction form onto the capacity-mean-free subspace.
    Residuals use the supplied matrices. Never use to remove a bath leak.
    """
    return _evolve(capacity_J_K, conductance_W_K, initial_rise_K, duration_s,
                   offsets_s, impulses_J, insulated=True)[0]


def _rate_mix(lo, hi, offsets, ceiling):
    """Check the stored binary inputs before rounding reciprocal widths."""
    from fractions import Fraction

    widths, fractions = [], []
    for values in zip(lo, hi, offsets, ceiling, strict=True):
        a, b, t, rate = (Fraction(float(x)) for x in values)
        d = 1/rate
        if d/2 > min(t-a, b-t):
            raise ValueError("pulse mean cannot be attained under the rate ceiling")
        free = b-a-d
        widths.append(float(d))
        fractions.append(float((t-a-d/2)/free) if free else 0.)
    return np.array(widths), np.array(fractions)


def _limited_gap(lo, hi, offsets, rates, age, ceiling):
    """Extremal modal shifts for normalized power densities bounded by ceiling."""
    from scipy.special import hyp1f1
    width, late = _rate_mix(lo, hi, offsets, ceiling)
    instant = np.exp(-age[1:]*rates)
    slow = np.nonzero(abs((hi-lo)[:, None]*rates) < .5)

    def uniform(center, span):
        # Mean exponential on the interval, minus its tangent at the
        # prescribed pulse mean. The tangent contribution cancels after
        # mixing, and the slow-mode calculation retains second-order terms.
        diff = (center-offsets)[:, None]*rates
        z = -span[:, None]*rates
        end_age = np.maximum(0., age[0, 0]-center-span/2)
        value = np.exp(-end_age[:, None]*rates)*np.divide(
            np.expm1(z), z, out=np.ones_like(z), where=z != 0)-instant*(1+diff)
        x, y = diff[slow], z[slow]/2
        # sinh(y)/y - 1 is the even part of phi_1(y) minus one.
        spread = y*y*(hyp1f1(1., 4., y)+hyp1f1(1., 4., -y))/12
        value[slow] = instant[slow]*(.5*x*x*hyp1f1(1., 3., x)+np.exp(x)*spread)
        return value

    early_width, late_width = (1-late)*width, late*width
    minimum = uniform(offsets, width)
    maximum = ((1-late[:, None])*uniform(lo+early_width/2, early_width)
               +late[:, None]*uniform(hi-late_width/2, late_width))
    return np.maximum(minimum, 0.), np.maximum(maximum, 0.)


def _uncertainty(C, U, rates, age, weights, phi, offsets, support, previous, ceiling):
    """Deviations from instantaneous-centroid history under fixed pulse energies."""
    def transfer(kernel):
        transition = (U*kernel) @ U.T @ C
        return (np.maximum(transition, 0.) @ previous+
                np.minimum(transition, 0.) @ previous[:, ::-1])
    final = transfer(np.exp(-age[0]*rates))
    integral = transfer(age[0]*phi[0])
    delta = None
    if support is not None and len(offsets):
        lo, hi = support.T
        if np.any((lo < 0) | (lo > offsets) | (offsets > hi) | (hi > age[0, 0])):
            raise ValueError("each pulse support must contain its mean within the segment")
        # Each modal decay is convex in deposition time. At fixed mean
        # its expectation lies between the mean value and the endpoint
        # mixture. The integrated decay has the opposite defect / rate.
        total = hi-lo
        late = np.divide(offsets-lo, total, out=np.zeros_like(lo), where=total > 0)
        left = np.exp(-(age[0, 0]-lo[:, None])*rates)
        right = np.exp(-(age[0, 0]-hi[:, None])*rates)
        gap = left+late[:, None]*(right-left)-np.exp(-age[1:]*rates)
        # For small arguments subtract the common tangent analytically.
        # exp(x)-1-x = x² phi_2(x), retaining very slow modes.
        from scipy.special import hyp1f1
        small = abs(total[:, None]*rates) < .5
        i, j = np.nonzero(small)
        x, y = (lo[i]-offsets[i])*rates[j], (hi[i]-offsets[i])*rates[j]
        gap[i, j] = .5*np.exp(-age[i+1, 0]*rates[j])*(
            (1-late[i])*x*x*hyp1f1(1., 3., x)+late[i]*y*y*hyp1f1(1., 3., y))
        low, high = np.zeros_like(gap), np.maximum(gap, 0.)
        if ceiling is not None:
            low, high = _limited_gap(lo, hi, offsets, rates, age, ceiling)
        first, last = weights[1:]*low, weights[1:]*high
        delta = np.stack((np.minimum(first, last).sum(axis=0),
                          np.maximum(first, last).sum(axis=0)))
        for result, a, b in ((final, first, last),
                             (integral, *(np.divide(-x, rates, out=np.zeros_like(x), where=rates != 0)
                                          for x in (first, last)))):
            bounds = np.column_stack((np.minimum(a, b).sum(axis=0),
                                      np.maximum(a, b).sum(axis=0)))
            result += np.maximum(U, 0.) @ bounds+np.minimum(U, 0.) @ bounds[:, ::-1]
    return final, integral, delta


def _evolve(capacity_J_K, conductance_W_K, initial_rise_K, duration_s,
            offsets_s, impulses_J, support_s=None, previous=None, max_rate_per_s=None, tape=None, *, insulated=False):
    n = len(initial_rise_K)
    if not n:
        raise ValueError("empty thermal system")
    C = _symmetric(capacity_J_K, n, "capacity")
    K = _symmetric(conductance_W_K, n, "conductance")
    start = _array(initial_rise_K, (n,), "rise")
    dt = float(_array(duration_s, (), "duration"))
    t = _array(offsets_s, (len(offsets_s),), "offsets")
    if dt <= 0 or np.any((t < 0) | (t > dt)):
        raise ValueError("positive duration and in-segment pulse offsets required")
    if not len(t) and np.shape(impulses_J) == (0,):
        impulses_J = np.empty((0, n))
    q = _array(impulses_J, (len(t), n), "impulses")
    try:
        if insulated:
            from scipy.linalg import null_space
            if np.any(abs(K.sum(axis=1)) > 64*n*np.finfo(float).eps*abs(K).sum(axis=1)):
                raise ValueError("insulated network requires zero conductance row sums")
            mass = C.sum(axis=0)
            total = mass.sum()
            if total <= 0:
                raise ValueError("positive total capacity required")
            basis = null_space(mass[None,:])
            rates, modes = eigh(basis.T @ K @ basis, basis.T @ C @ basis)
            U = basis @ modes
        else:
            rates, U = eigh(K, C)
    except np.linalg.LinAlgError as exc:
        raise ValueError("check positive definite capacity and matrix conditioning") from exc
    if len(rates) and rates[0] < -64*n*np.finfo(float).eps*np.max(abs(rates)):
        raise ValueError("negative decay rate: check passive conductance")
    # Propagate the initial state as an equivalent impulse C T(0).
    # Each modal amplitude decays for exactly the remaining time.
    age = np.r_[dt, dt-t][:, None]
    z = -age*rates
    weights = np.vstack((start @ C, q)) @ U
    phi = np.divide(np.expm1(z), z, out=np.ones_like(z), where=z != 0)
    end = U @ (weights*np.exp(z)).sum(axis=0)
    integral = U @ (weights*age*phi).sum(axis=0)
    if insulated:
        from math import fsum
        energy = np.r_[mass*start, q.ravel()]
        end += fsum(energy)/total
        integral += fsum(np.r_[mass*start*dt, (q*age[1:]).ravel()])/total
    defect = C @ (end-start)+K @ integral-q.sum(axis=0)
    if not np.isfinite([end, integral, defect]).all():
        raise ArithmeticError("nonfinite pulse evolution")
    if max_rate_per_s is not None:
        max_rate_per_s = _array(max_rate_per_s, (len(t),), "pulse rate ceilings")
        if support_s is None or np.any(max_rate_per_s <= 0):
            raise ValueError("supply positive pulse rate ceilings and time supports")
    if support_s is not None:
        if not len(t) and np.shape(support_s) == (0,):
            support_s = np.empty((0, 2))
        support_s = _array(support_s, (len(t), 2), "pulse time supports")
        if previous is None:
            previous = np.zeros((n, 2))
    bounds = None if previous is None else _uncertainty(
        C, U, rates, age, weights, phi, t, support_s, previous, max_rate_per_s)
    if tape is not None:
        tape.append((C, U, rates, np.exp(z[0]), dt*phi[0], None if bounds is None else bounds[2]))
    return (end, integral, defect), None if bounds is None else bounds[:2]


def _readout(spec, history, tape, n, segments):
    """Reverse one signed channel before bounding pulse timing errors."""
    if (not isinstance(spec, dict) or not set(spec) & {"end", "integral_per_s"}
            or set(spec)-{"end", "integral_per_s", "waveform_panels", "waveform_ids"}):
        raise ValueError("supply end or integral_per_s weights per readout")
    panels = spec.get("waveform_panels")
    ids = spec.get("waveform_ids")
    if ((panels is not None and (type(panels) is not int or panels < 1))
            or (ids is not None and (panels is None or not isinstance(ids, list)
                                     or len(ids) != len(history) or any(not isinstance(row, list) for row in ids)))):
        raise ValueError("positive waveform_panels and optional waveform_ids by segment required")
    groups = {}
    shape = (len(history), n)
    def coefficients(key):
        return _array(spec[key], shape, key) if key in spec else np.zeros(shape)
    end = coefficients("end")
    area = coefficients("integral_per_s")
    value = 0.
    separate = np.zeros(2)
    for row, f, g in zip(history, end, area, strict=True):
        for weights, name, interval in ((f, "end_rise_K", "end_range_K"),
                                        (g, "integral_K_s", "integral_range_K_s")):
            x = weights @ row[name]
            value += x
            if interval not in row:
                separate += x
                continue
            pair = np.asarray(row[interval])
            separate += np.maximum(weights, 0.) @ pair+np.minimum(weights, 0.) @ pair[:, ::-1]
    future = np.zeros(n)
    result = np.full(2, value)
    for i in reversed(range(len(history))):
        C, U, rates, terminal, integrated, delta = tape[i]
        f, g = (future+end[i]) @ U, area[i] @ U
        if panels is not None:
            from ._pulse_kernel import collect
            collect(groups, segments[i], None if ids is None else ids[i], (rates, U, f, g), i)
        if delta is not None:
            # For a fixed pulse mass and mean, integral and endpoint
            # corrections have opposite signs and ratio -1/rate. Divide
            # the small correction first to avoid amplifying a zero mode.
            change = delta*f-np.divide(delta, rates, out=np.zeros_like(delta),
                                        where=rates != 0)*g
            result += np.sort(change, axis=0).sum(axis=1)
        future = C @ (U @ (f*terminal+g*integrated))
    extra = {}
    if panels is not None:
        from ._pulse_kernel import envelope
        extra["waveform_range_K"] = envelope(groups, panels, value)
    return dict(**extra, instantaneous_K=float(value), range_K=result.tolist(),
                separate_range_K=separate.tolist())


def solve(*, capacity_J_K, initial_rise_K, segments, readouts=None, diagonal_reference=False,
          mode_references=None, window_observations=None, window_calibration=None,
          window_holdouts=None, pair_reference=None, window_holdout_contrasts=None,
          window_holdout_check=None):
    """Evolve signed rises above a fixed datum, with piecewise constant K."""
    if window_holdouts is not None and (
            not isinstance(window_holdouts, list) or not window_holdouts
            or not all(isinstance(k, str) for k in window_holdouts)
            or len(set(window_holdouts)) != len(window_holdouts)
            or not isinstance(mode_references, dict) or not set(window_holdouts) <= mode_references.keys()
            or not isinstance(window_observations, dict) or set(window_holdouts) & window_observations.keys()):
        raise ValueError("supply distinct unobserved mode names alongside observations")
    if window_holdout_check is not None:
        from ._pulse_validation import check, parse_check
        validation = parse_check(window_holdout_check, window_holdouts)
    if window_holdout_contrasts is not None:
        from ._pulse_calibration import parse_contrasts
        window_holdout_contrasts = parse_contrasts(window_holdout_contrasts, window_holdouts)
    if window_calibration is not None and window_observations is None:
        raise ValueError("window calibration requires window observations")
    if type(diagonal_reference) is not bool:
        raise ValueError("diagonal_reference must be boolean")
    if not segments:
        raise ValueError("at least one thermal segment required")
    state = initial_rise_K
    history = []
    if readouts is not None and (not isinstance(readouts, dict) or not readouts
                                 or any(not isinstance(k, str) or not k.strip() for k in readouts)):
        raise ValueError("supply named readouts")
    tape = [] if readouts else None
    previous = None
    for segment in segments:
        values, ranges = _evolve(capacity_J_K, initial_rise_K=state, previous=previous, tape=tape, **segment)
        state, integral, defect = values
        history.append(dict(end_rise_K=state.tolist(), integral_K_s=integral.tolist(),
                            balance_error_J=defect.tolist()))
        if ranges is not None:
            previous, exposure = ranges
            history[-1].update(end_range_K=(state[:, None]+previous).tolist(),
                               integral_range_K_s=(integral[:, None]+exposure).tolist())
    if diagonal_reference:
        from .pulse_reference import diagonal_history
        controls = diagonal_history(capacity_J_K, initial_rise_K, segments)
        for row, control in zip(history, controls, strict=True):
            row["diagonal_reference"] = control
    result = dict(history=history)
    if pair_reference is not None:
        from .pulse_pair import from_segment
        result["pair_reference"] = from_segment(capacity_J_K, initial_rise_K, segments, pair_reference)
    if mode_references is not None:
        from .pulse_reference import mode_history
        if (not isinstance(mode_references,dict) or not mode_references
                or any(not isinstance(k,str) or not k.strip() for k in mode_references)):
            raise ValueError("supply named mode references")
        refs = result["mode_references"] = {}
        if window_observations is not None and (
                not isinstance(window_observations, dict) or not window_observations
                or not window_observations.keys() <= mode_references.keys()):
            raise ValueError("supply observations keyed by mode reference name")
        kernels = {}
        for name, spec in mode_references.items():
            if name not in (window_observations or {}) and name not in (window_holdouts or []):
                refs[name] = mode_history(capacity_J_K, initial_rise_K, segments, spec)
                continue
            from ._shared_pulse import projection
            if not isinstance(spec, dict) or not {"terms", "windows_s"} <= spec.keys():
                raise ValueError("observed mode references need terms and windows_s")
            refs[name], kernels[name] = projection(
                capacity_J_K, initial_rise_K, segments, spec, return_kernel=True)
        if kernels:
            from ._pulse_fit import fit
            result["window_fit"] = fit(window_observations, kernels, refs,
                                       window_calibration, mode_references, window_holdout_contrasts)
            if window_holdout_check is not None:
                result["holdout_check"] = check(validation, window_calibration, mode_references,
                                                window_holdout_contrasts, result["window_fit"])
    elif window_observations is not None:
        raise ValueError("window observations require mode references")
    if readouts:
        result["readouts"] = {k: _readout(v, history, tape, len(state), segments) for k, v in readouts.items()}
    return result
