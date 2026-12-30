"""Exposure means of relative surface motion under translational base drive."""
from collections import Counter
from itertools import combinations

import numpy as np
from scipy.linalg import expm

from .base_probe_calibration import (common_response, delayed_modes, delayed_response,
                                     mode_intervals, sensitivity_range)
from .base_probe_line import line_probe
from .base_probe_patch import patch_probe
from .frame import _array
from .sensor_log import reduce_logs
from .transfer import _project


def _edge_terms(operator, index, state, a, b, left, right):
    """Integrate f' with the two linear endpoint weights on one drive piece."""
    # On local s in [0,1] add z'=f'(left+s*h), r'=z with zero initial
    # values. The moments z(1) and r(1) integrate f' and (1-s)*f'.
    h = right-left
    system = np.pad(operator*h, ((0, 2), (0, 2)))
    system[-2, :-2] = operator[index]
    system[-1, -2] = 1.
    total, opening = expm(system)[-2:, :-2] @ state
    fraction = h/(b-a)
    return fraction*np.array([(b-right)/(b-a)*total+fraction*opening,
                              (left-a)/(b-a)*total+fraction*(total-opening)])


def _means(windows, times, force, q, velocity, square, decay, tau, gradients=None):
    """Integrate each modal displacement locally, restarting the area at a gate edge."""
    means = np.zeros((len(windows), len(square)))
    filtered = np.zeros_like(means)
    for j, (w2, damping) in enumerate(zip(square, decay)):
        operator = np.array([[0, 1, 0, 0, 0], [-w2, -damping, 1, 0, 0],
                             [0, 0, 0, 1, 0], [0, 0, 0, 0, 0], [1, 0, 0, 0, 0]])
        slopes = np.diff(force[:, j])/np.diff(times)
        states = np.zeros((len(times)-1, 5 if tau is None else 7))
        states[:, :4] = np.column_stack((q[:-1, j], velocity[:-1, j], force[:-1, j], slopes))
        if tau is not None:
            operator = np.pad(operator, ((0, 2), (0, 2)))
            operator[5, 0], operator[5, 5], operator[6, 5] = 1/tau, -1/tau, 1.
            # The lag runs continuously, including between exposures.
            for i in range(len(states)-1):
                states[i+1, 5] = expm(operator*(times[i+1]-times[i]))[5] @ states[i]
        for row, (a, b) in enumerate(windows):
            for i in range(np.searchsorted(times, a, side="right")-1, np.searchsorted(times, b)):
                left, right = max(a, times[i]), min(b, times[i+1])
                state = states[i]
                if left > times[i]:
                    state = expm(operator*(left-times[i])) @ state
                    state[4::2] = 0.
                end = expm(operator*(right-left)) @ state
                if gradients is not None:
                    gradients[row, :, j] += _edge_terms(
                        operator, 0 if tau is None else 5, state, a, b, left, right)
                means[row, j] += end[4]
                filtered[row, j] += end[-1]
    if not np.isfinite([means, filtered]).all():
        raise ArithmeticError("nonfinite probe response")
    return means/np.diff(windows), filtered/np.diff(windows)


def _forcing(times, force, b):
    j = np.searchsorted(times, b)
    fraction = (b-times[j-1])/(times[j]-times[j-1])
    final = (1-fraction)*force[j-1]+fraction*force[j]
    values = np.abs(np.vstack((force[:j], final)))
    # For a damped oscillator, d||(q', omega*q)||/dt <= |force|.
    # Trapezoids overestimate absolute values of linear ramps.
    impulse = np.diff(np.r_[times[:j], b]) @ (.5*values[1:]+.5*values[:-1])
    return impulse, values.max(axis=0)


def _mode_motion(times, force, square, decay):
    """Uniform bounds for initially resting modes with piecewise linear forcing."""
    # Differentiating the modal ODE gives the same oscillator driven by
    # F', with initial velocity F(0). Bound the energy of that oscillator.
    omega = np.sqrt(square)
    impulse, peak = _forcing(times, force, times[-1])
    variation = abs(force[0])+abs(np.diff(force, axis=0)).sum(axis=0)
    speed = np.minimum(impulse, variation/omega)
    acceleration = np.minimum(variation, peak+(decay+omega)*impulse)
    # Between drive knots q'' is a free oscillator. Its derivative jumps
    # by exactly the force slope jump, while q'' stays continuous.
    slopes = np.diff(force, axis=0)/np.diff(times)[:, None]
    jerk = np.hypot(omega*force[0], slopes[0]-decay*force[0])
    jerk += abs(np.diff(slopes, axis=0)).sum(axis=0)
    acceleration = np.minimum(acceleration, jerk/omega)
    # Bound q' through F'=q'''+d q''+omega² q'. Keep the joint energy
    # constraint on (q''', omega q'') as well as separate estimates.
    pair = np.minimum(jerk+decay*acceleration, jerk*np.hypot(1., decay/omega))
    speed = np.minimum(speed, (abs(slopes).max(axis=0)+pair)/square)
    displacement = np.minimum(impulse/omega, (peak+acceleration+decay*speed)/square)
    return displacement, speed, acceleration


def _tail_motion(windows, times, force, square, decay, projection):
    """Control motion lost to discarded modes, before or after a common lag."""
    displacement, speed, acceleration = _mode_motion(times, force, square, decay)
    # Either integrate the velocity against a linear gate weight or
    # divide the difference of a gate mean and endpoint by the width.
    edge = np.minimum(speed/2, 2*displacement/np.diff(windows)) @ projection
    v, a = float(speed @ projection), float(acceleration @ projection)
    if not np.isfinite(edge).all() or not np.isfinite([v, a]).all():
        raise ArithmeticError("nonfinite omitted motion bound")
    return dict(each_endpoint_m_s=edge.tolist(), speed_m_s=v, acceleration_m_s2=a)


def _lagged_transient(a, b, knots, tau, first, second, envelope, original):
    """Twice integrate each free term against the causal filtered window."""
    prior = (knots < a)[:, None]
    span = np.clip(b-knots, 0., b-a)[:, None]
    peak = -np.expm1(-(b-a)/tau)
    weight = -np.expm1(-span/tau)*np.exp(-np.maximum(a-knots, 0.)[:, None]/tau)
    slope = np.where(prior, weight, -np.exp(-span/tau))/tau
    # One closing endpoint, optionally the slope jump at opening, plus
    # the integral of the absolute piecewise second derivative.
    radius = envelope*np.where(prior, 2+2*peak-weight, 1+weight)/tau
    use = radius < original
    adjustment = np.where(use, slope*second-weight*first, 0.)
    return adjustment, np.minimum(original, radius)


def _decaying_terms(square, decay, displacement, velocity, signed, tau):
    """Signed oscillatory coefficients of the lagged free terms at each knot."""
    half = decay/2
    under = square > half**2
    nu = np.sqrt(square[under]-half[under]**2)
    rate = -half[under]+1j*nu
    u = displacement[:, under]
    v = velocity[:, under]
    amplitude = (u-1j*((v+half[under]*u)/nu))*signed[under]/(1+tau*rate)
    return under, amplitude


def _decay_bound(a, knots, span, tau, terms, omega, half, extra, radius):
    """Keep the known sensor exponential and bound the oscillatory integral."""
    under, amplitude = terms
    age = np.maximum(a-knots, 0.)[:, None]
    width = span[:, None]
    # For pole p, |integral exp(p*t) dt| <= min(width, (1+exp(-half*width))/|p|).
    rate = half[under]
    duration = np.minimum(width, (1+np.exp(-rate*width))/omega[under])
    bound = abs(amplitude)*np.exp(-rate*age)*duration
    memory = amplitude.real*tau*np.exp(-age/tau)*np.expm1(-width/tau)
    correction, allowance = extra.copy(), radius.copy()
    use = bound < radius[:, under]
    correction[:, under] = np.where(use, memory, extra[:, under])
    allowance[:, under] = np.minimum(bound, radius[:, under])
    return correction, allowance


def _coherent_bound(a, knots, span, tau, terms, square, half, centers, radii):
    """Combine free terms on each underdamped mode before bounding its real part."""
    under, amplitude = terms
    center = centers.sum(0)
    radius = radii.sum(0)
    age = np.maximum(a-knots, 0.)[:, None]
    width = span[:, None]
    pole = -half[under]+1j*np.sqrt(square[under]-half[under]**2)
    area = amplitude*np.exp(age*pole)*np.expm1(width*pole)/pole
    memory = amplitude.real*tau*np.exp(-age/tau)*np.expm1(-width/tau)
    joint = abs(area.sum(0))
    # Near cancellation or a repeated pole keep the earlier enclosure.
    scale = (abs(amplitude)*np.exp(-age*half[under])*width+abs(memory)).sum(0)
    use = (joint < radius[under]) & (joint > np.sqrt(np.finfo(float).eps)*scale)
    center[under] = np.where(use, memory.sum(0), center[under])
    radius[under] = np.where(use, joint, radius[under])
    return center.sum(), radius.sum()


def _free_envelope(a, knots, span, tau, square, half, u, v, signed):
    """Bound the lagged free area even at repeated mechanical or lag poles."""
    # q(t)=exp(-half*t)[u cosh(g*t)+(v+half*u) sinh(g*t)/g].
    # Bound cosh and sinh/g by exp(Re(g)*t) and t times that,
    # then bound the lag and oscillator exponentials by their slower rate.
    gap = np.sqrt(np.maximum(half**2-square, 0.))
    slow = half.copy()
    np.divide(square, half+gap, out=slow, where=gap > 0)
    rate = np.minimum(1/tau, slow)
    age = np.maximum(a-knots, 0.)[:, None]
    width = span[:, None]

    def limits(power):
        # Avoid dividing by zero in the undamped limit.
        peak = np.full_like(rate, np.inf)
        np.divide(power, rate, out=peak, where=rate > 0)
        t = np.clip(peak, age, age+width)
        upper = t**power*np.exp(-rate*t)
        fast = np.maximum(1/tau, half)
        end = age+width
        lower = np.minimum(age**power*np.exp(-fast*age), end**power*np.exp(-fast*end))
        # At a triple pole on a one-ulp gate both endpoints may round
        # together. Keep just the sign if their difference is ill-conditioned.
        lower = np.where(upper-lower <= np.sqrt(np.finfo(float).eps)*upper, 0., lower)
        # At real poles cosh >= 1 and sinh(g*t)/g >= t.
        return np.where(half**2 >= square, lower, -upper), upper

    center = np.zeros_like(u)
    radius = np.zeros_like(u)
    for power, factor in ((1, u), (2, .5*(v+half*u))):
        low, high = limits(power)
        center += factor*((high+low)/2)
        radius += abs(factor)*((high-low)/2)
    return center*width*signed/tau, radius*width*abs(signed)/tau


def _tail_correction(windows, times, force, square, decay, signed, tau):
    """Project the affine particular solution and bound each free transient."""
    omega = np.sqrt(square)
    rate = np.diff(force, axis=0)/np.diff(times)[:, None]/square
    start = force[:-1]/square-decay*rate/square
    # Cancel each jump of the particular displacement and velocity.
    jumps = np.diff(rate, axis=0, prepend=np.zeros_like(rate[:1]))
    displacement = decay*jumps/square
    displacement[0] -= force[0]/square
    amplitude = np.hypot(displacement, jumps/omega)*abs(signed)
    duration = 2*np.hypot(omega, decay)/square
    if tau is not None:
        # Primitives r'=q and s'=r on each free segment, with
        # r=-(q'+d*q)/omega² and s=-(q+d*r)/omega².
        first = (jumps-decay*displacement)/square
        second = -(displacement+decay*first)/square
        ratio = decay/omega
        envelope = amplitude*np.hypot(1-ratio**2, ratio)/square
        terms = _decaying_terms(square, decay, displacement, -jumps, signed, tau)
        refined, remaining, decayed, allowances = [], [], [], []
        bounded, radii, grouped, joint = [], [], [], []
    values, slopes = start @ signed, rate @ signed
    # Filter the signed sum once. The common initial reading is already
    # in the retained response. The particular value can jump at a knot.
    operator = np.zeros((4, 4))
    operator[1, 2] = 1.
    if tau is None:
        operator[3, 1] = 1.
    else:
        operator[0, :2] = [-1/tau, 1/tau]
        operator[3, 0] = 1.
    states = np.zeros((len(values), 4))
    states[:, 1:3] = np.column_stack((values, slopes))
    if tau is not None:
        for i in range(len(states)-1):
            states[i+1, 0] = expm(operator*(times[i+1]-times[i]))[0] @ states[i]
    corrections, bounds = [], []
    for a, b in windows:
        area = 0.
        for i in range(np.searchsorted(times, a, side="right")-1, np.searchsorted(times, b)):
            left, right = max(a, times[i]), min(b, times[i+1])
            state = states[i]
            if left > times[i]:
                state = expm(operator*(left-times[i])) @ state
                state[3] = 0.
            area += expm(operator*(right-left))[3] @ state
        corrections.append(float(area/(b-a)))
        # For a free term integrate omega² q = -(q'+d q)' and use the
        # energy norm at both ends. Earlier gates cannot overlap more.
        overlap = np.clip(b-times[:-1], 0., b-a)
        original = np.minimum(overlap[:, None], duration)*amplitude
        bounds.append(float(original.sum()/(b-a)))
        if tau is not None:
            extra, radius = _lagged_transient(a, b, times[:-1], tau, first*signed,
                                             second*signed, envelope, original)
            refined.append(float((area+extra.sum())/(b-a)))
            remaining.append(float(radius.sum()/(b-a)))
            memory, allowance = _decay_bound(a, times[:-1], overlap, tau, terms,
                                            omega, decay/2, extra, radius)
            decayed.append(float((area+memory.sum())/(b-a)))
            allowances.append(float(allowance.sum()/(b-a)))
            center, envelope_area = _free_envelope(
                a, times[:-1], overlap, tau, square, decay/2, displacement, -jumps, signed)
            selected = np.where(envelope_area < allowance, center, memory)
            bounded.append(float((area+selected.sum())/(b-a)))
            best = np.minimum(allowance, envelope_area)
            radii.append(float(best.sum()/(b-a)))
            offset, bound = _coherent_bound(a, times[:-1], overlap, tau, terms, square,
                                             decay/2, selected, best)
            grouped.append(float((area+offset)/(b-a)))
            joint.append(float(bound/(b-a)))
    result = dict(correction_m=corrections, remainder_m=bounds)
    if tau is not None:
        result.update(lag_correction_m=refined, lag_remainder_m=remaining,
                      decay_correction_m=decayed, decay_remainder_m=allowances,
                      envelope_correction_m=bounded, envelope_remainder_m=radii,
                      coherent_correction_m=grouped, coherent_remainder_m=joint)
    if not np.isfinite(list(result.values())).all():
        raise ArithmeticError("nonfinite tail correction")
    return result


def _truncation(windows, times, candidate, axis, nodes, tail, window_bounds, lag_bounds,
                correction, tau):
    square, decay, force, free, vectors = tail()
    weights = np.zeros((nodes, 3))
    weights[candidate["vertices"]] = np.outer(candidate["weights"], axis)
    signed = weights.ravel()[free] @ vectors
    projection = np.abs(signed)
    omega = np.sqrt(square)
    bounds = []
    for a, b in windows:
        impulse, _ = _forcing(times, force, b)
        # Integrate q'' + d q' + omega² q = F over the gate. The
        # same bounds hold after a unit-gain positive causal lag.
        integral = impulse*(3+2*decay/omega)/square
        bounds.append(float(projection @ np.minimum(impulse/omega, integral/(b-a))))
    if not np.isfinite(bounds).all():
        raise ArithmeticError("nonfinite modal truncation bound")
    result = dict(omitted_count=len(square), bound_m=bounds)
    if correction:
        result.update(_tail_correction(windows, times, force, square, decay, signed, tau))
    if lag_bounds:
        # The initial indication is a shared additive term in both models.
        result["lag_bounds"] = _lag_bounds(windows, times, force, square, decay, projection, 0.)
    if window_bounds:
        result["window_bounds"] = _tail_motion(windows, times, force, square, decay, projection)
    return result


def _memory_bounds(a, b, initial):
    """Uniform derivative bounds for the gate mean of initial*exp(-t/tau)."""
    if not initial:
        return 0., 0.
    # Endpoint derivatives of tau*exp(-t/tau) are (1+x) exp(-x)
    # and x^3 exp(-x)/t for x=t/tau. The second vanishes at t=0.
    # Subtracting two nonnegative terms costs at most their maximum.
    scale = abs(initial)/(b-a)
    second = 27*np.exp(-3.)*scale/(a if a else b)
    if not a:
        return scale, second
    # For a late narrow gate bound the integrand derivatives directly.
    # |x^3 (x-2) exp(-x)| has interior peaks at 3 ± sqrt(3).
    peaks = (3-np.sqrt(3.), 3+np.sqrt(3.))
    curvature = max(abs(x**3*(x-2))*np.exp(-x) for x in peaks)
    return (min(scale, 4*np.exp(-2.)*abs(initial)/a),
            min(second, curvature*abs(initial)/a/a))


def _lag_bounds(windows, times, force, square, decay, projection, initial):
    """Bound first and second derivatives of indicated gate means w.r.t. lag."""
    omega = np.sqrt(square)
    speed, curvature = [], []
    weights = np.abs(projection)
    for a, b in windows:
        impulse, peak = _forcing(times, force, b)
        velocity = weights @ impulse
        displacement = weights @ (impulse/omega)
        acceleration = weights @ (peak+(decay+omega)*impulse)
        # The first lag derivative is minus velocity after two lags.
        # The second is twice acceleration after three. Each cascade
        # has unit L1 norm; an interval mean also admits endpoint bounds.
        first0, second0 = _memory_bounds(a, b, initial)
        speed.append(min(velocity, 2*displacement/(b-a))+first0)
        curvature.append(min(2*acceleration, 4*velocity/(b-a))+second0)
    if not np.isfinite([speed, curvature]).all():
        raise ArithmeticError("nonfinite lag sensitivity bound")
    return dict(first_m_s=list(map(float, speed)), second_m_s2=list(map(float, curvature)))


def _rates(impulse, peak, square, decay, projection, tau, initial):
    weights = np.abs(projection)
    speed = weights @ impulse
    raw_acceleration = weights @ (peak+(decay+np.sqrt(square))*impulse)
    acceleration = raw_acceleration
    if tau is not None:
        acceleration = min(acceleration, 2*speed/tau)+abs(initial)/tau/tau
        speed += abs(initial)/tau
    return speed, acceleration, raw_acceleration


def _window_bounds(windows, times, force, square, decay, projection, gradients, tau, initial):
    """Linearize a variable-width mean, bounding curvature throughout the history."""
    derivatives = gradients @ projection
    impulse, peak = _forcing(times, force, times[-1])
    speed, acceleration, raw_acceleration = _rates(impulse, peak, square, decay, projection, tau, initial)
    if tau is not None and initial:
        operator = np.array([[-1/tau]])
        for j, (a, b) in enumerate(windows):
            state = np.array([initial*np.exp(-a/tau)])
            derivatives[j] += _edge_terms(operator, 0, state, a, b, a, b)
    if not np.isfinite([speed, acceleration, raw_acceleration]).all() or not np.isfinite(derivatives).all():
        raise ArithmeticError("nonfinite window sensitivity")
    return dict(endpoint_derivatives_m_s=derivatives.tolist(), speed_m_s=float(speed),
                acceleration_m_s2=float(acceleration), raw_acceleration_m_s2=float(raw_acceleration))


def _gate_motion(motion, projection, windows, tau, initial):
    """Uniform second derivative of a gate mean under a common time translation."""
    displacement, speed, acceleration = motion
    if tau is not None:
        # tau*y' = q-y, tau*y'' = q'-y'. The zero-memory lag also
        # contracts the derivative suprema since q(0)=q'(0)=0.
        filtered = np.minimum(speed, 2*displacement/tau)
        acceleration = np.minimum(acceleration, (speed+filtered)/tau)
        speed = filtered
    widths = np.diff(windows)
    bound = np.minimum(acceleration, 2*speed/widths) @ abs(projection)
    if tau is not None and initial:
        bound += abs(initial)*(-np.expm1(-widths[:, 0]/tau))/(tau*widths[:, 0])
    if not np.isfinite(bound).all():
        raise ArithmeticError("nonfinite delay motion bound")
    return bound


def _delay_samples(delays, points, windows, times, force, q, velocity, square, decay,
                   phi, axis, tau, initial, tail, correction, *, motion_bounds=False, rate_ppm=0.):
    if rate_ppm:
        windows = windows*(1+rate_ppm*1.e-6)
        if (windows.min()+delays[0] < times[0] or windows.max()+delays[-1] > times[-1]):
            raise ValueError("scaled exposures must lie inside base history")
    shifted = (windows[None, :, :]+delays[:, None, None]).reshape(-1, 2)
    if not np.all(np.diff(shifted) > 0):
        raise ValueError("shifted exposure collapsed")
    _, means = _means(shifted, times, force, q, velocity, square, decay, tau)
    memory = 0.
    if tau is not None:
        width = np.diff(shifted)[:, 0]/tau
        memory = initial*np.exp(-shifted[:, 0]/tau)*(-np.expm1(-width)/width)
    impulse, peak = _forcing(times, force, times[-1])
    if motion_bounds:
        retained = _mode_motion(times, force, square, decay)
        if tail is not None:
            w2, damping, forcing, free, vectors = tail()
            omitted = _mode_motion(times, forcing, w2, damping)
    samples, curvature, extra = [], [], []
    for point in points:
        # The common initial indication cancels in a translated difference.
        change = point.get("difference", False)
        local = phi.reshape(-1, 3, len(square))[point["vertices"]]
        projection = np.einsum("i,j,ijk->k", point["weights"], axis, local)
        values = (means @ projection+(0. if change else memory)).reshape(len(delays), len(windows))
        samples.append(dict(fraction=point.get("fraction"), predicted_m=values))
        # For fixed width the second derivative is the average acceleration
        # or, equivalently, a difference of speeds divided by the width.
        speed, acceleration, _ = _rates(impulse, peak, square, decay, projection, tau,
                                         0. if change else initial)
        curvature.append(np.minimum(acceleration, 2*speed/np.diff(windows).ravel()))
        if motion_bounds:
            curve = _gate_motion(retained, projection, windows, tau, 0. if change else initial)
            curvature[-1] = np.minimum(curvature[-1], curve)
        if tail is not None:
            truncation = _truncation(shifted, times, point, axis, len(phi)//3, tail,
                                     True, False, correction, tau)
            motion = truncation.pop("window_bounds")
            extra.append(np.minimum(motion["acceleration_m_s2"],
                                    2*motion["speed_m_s"]/np.diff(windows).ravel()))
            if motion_bounds:
                weights = np.zeros((len(phi)//3, 3))
                weights[point["vertices"]] = np.outer(point["weights"], axis)
                curve = _gate_motion(omitted, weights.ravel()[free] @ vectors, windows, tau, 0.)
                extra[-1] = np.minimum(extra[-1], curve)
            samples[-1]["truncation"] = {k: np.reshape(v, values.shape)
                                         for k, v in truncation.items() if k.endswith("_m")}
    return samples, curvature, extra


def _fit_delays(delays, table, basis, readings, windows, times, force, q, velocity,
                square, decay, phi, axis, tau, initial, tail, correction, slide, prediction):
    if prediction is not None:
        windows = np.vstack((windows, prediction["windows_s"]))
    points = list(basis)
    if slide is not None:
        points.append(dict(vertices=slide["vertices"], weights=slide["weight_change"], difference=True))
    samples, curvature, extra = _delay_samples(
        delays, points, windows, times, force, q, velocity, square, decay,
        phi, axis, tau, initial, tail, correction)
    if prediction is not None:
        # Keep the extra gates out of all fitting and support selection.
        full_samples = samples
        full_curve = np.asarray(curvature)
        full_extra = np.asarray(extra)
        count = len(readings)
        samples = []
        for point in full_samples:
            sample = dict(point, predicted_m=point["predicted_m"][:, :count])
            if tail is not None:
                sample["truncation"] = {k: v[:, :count] for k, v in point["truncation"].items()}
            samples.append(sample)
        curvature = [x[:count] for x in curvature]
        extra = [x[:count] for x in extra]
    if slide is not None:
        motion = samples.pop()
        bending = curvature.pop()
        slide["delay_fit"] = delayed_response(
            table, samples, readings, delays, np.add(curvature, bending), motion)
        if tail is not None:
            bending = bending+extra.pop()
            slide["all_modes_delay_fit"] = delayed_modes(
                table, samples, readings, delays, np.add(curvature, extra)+bending, motion)
    result = dict(delay_fit=delayed_response(table, samples, readings, delays, np.array(curvature)))
    if tail is not None:
        result["all_modes_delay_fit"] = delayed_modes(
            table, samples, readings, delays, np.add(curvature, extra))
    if prediction is not None:
        from .base_probe_forecast import forecast

        target = result if slide is None else slide
        params = (prediction["tolerance_m"], slide is not None)
        target["forecast"] = dict(prediction, retained=forecast(
            table, full_samples, readings, delays, full_curve, target["delay_fit"], *params, False))
        if tail is not None:
            target["forecast"]["all_modes"] = forecast(
                table, full_samples, readings, delays, full_curve+full_extra,
                target["all_modes_delay_fit"], *params, True)
    return result


def evaluate(probes, structure, times, force, q, velocity, square, decay, phi, tail, group_data=None):
    """Preserve every admissible exterior projection, including empty and tied sets."""
    if not isinstance(probes, dict) or not probes:
        raise ValueError("name relative_probes")
    counts = Counter(tuple(sorted(face)) for cell in structure["tetrahedra"]
                     for face in combinations(cell, 3))
    faces = [face for face, n in counts.items() if n == 1]
    results = {}
    previous = None
    for name, spec in probes.items():
        if not isinstance(spec, dict) or spec.get("frame") != structure["frame"]:
            raise ValueError(f"probe {name} must use the structure frame")
        if set(spec)-{"point_m", "line_m", "normal", "patch_m", "response_uv", "fit_response",
                      "axis", "windows_s", "tolerance_m", "frame", "log", "readout",
                      "truncation_bound", "window_bounds", "tail_correction", "delay_knots_s", "slide_uv",
                      "forecast", "sweep_uv", "delay_motion_bounds", "free_density", "observed_change_m",
                      "observed_ends_m", "end_logs", "density_cap", "density_subdivisions"}:
            raise ValueError(f"unknown probe fields for {name}")
        fit = spec.get("fit_response", False)
        if type(fit) is not bool or (fit and ("log" not in spec or
                not isinstance(spec.get("response_uv"), dict) or "lower" not in spec["response_uv"])):
            raise ValueError("fit_response needs a log and response bounds")
        window_bounds = spec.get("window_bounds", False)
        if type(window_bounds) is not bool:
            raise ValueError("window_bounds must be boolean")
        correction = spec.get("tail_correction", False)
        if type(correction) is not bool:
            raise ValueError("tail_correction must be boolean")
        truncation = spec.get("truncation_bound", False)
        if type(truncation) is not bool:
            raise ValueError("truncation_bound must be boolean")
        axis = _array(spec["axis"], (3,), "axis")
        if not np.isclose(np.linalg.norm(axis), 1., rtol=0., atol=1e-12):
            raise ValueError("use a unit probe axis")
        windows = np.asarray(spec["windows_s"], float)
        if (windows.ndim != 2 or windows.shape[1] != 2 or not len(windows)
                or not np.all((times[0] <= windows) & (windows <= times[-1]))
                or not np.all(np.diff(windows) > 0)):
            raise ValueError("need positive probe windows inside base history")
        if "delay_knots_s" in spec:
            delays = np.asarray(spec["delay_knots_s"], float)
            if ((not fit and "sweep_uv" not in spec) or delays.ndim != 1 or len(delays) < 2
                    or not np.all(np.diff(delays) > 0)
                    or windows.min()+delays[0] < times[0] or windows.max()+delays[-1] > times[-1]):
                raise ValueError("need fit_response or sweep_uv and increasing shifts within history")
        motion_bounds = spec.get("delay_motion_bounds", False)
        if type(motion_bounds) is not bool or (motion_bounds and not {"sweep_uv", "delay_knots_s"} <= spec.keys()):
            raise ValueError("delay_motion_bounds requires a boolean, sweep and delay knots")
        prediction = None
        if "forecast" in spec:
            opts = spec["forecast"]
            if (not fit or "delay_knots_s" not in spec or not isinstance(opts, dict)
                    or set(opts) != {"windows_s", "tolerance_m"}):
                raise ValueError("forecast requires delay_knots_s and forecast windows_s, tolerance_m")
            gates = np.asarray(opts["windows_s"], float)
            tolerance = float(_array(opts["tolerance_m"], (), "forecast tolerance_m"))
            if (tolerance < 0 or gates.ndim != 2 or gates.shape[1] != 2 or not len(gates)
                    or not np.all(np.diff(gates) > 0) or gates.min()+delays[0] < times[0]
                    or gates.max()+delays[-1] > times[-1]):
                raise ValueError("need nonnegative tolerance and valid shifted forecast windows")
            prediction = dict(windows_s=gates.tolist(), tolerance_m=tolerance)
        if "response_uv" in spec and ("patch_m" not in spec or spec["response_uv"] is None):
            raise ValueError("response_uv requires patch_m and a response table")
        if "slide_uv" in spec and (not fit or spec["slide_uv"] is None):
            raise ValueError("slide_uv requires fit_response and a displacement in patch coordinates")
        if "free_density" in spec and ("sweep_uv" not in spec or type(spec["free_density"]) is not bool):
            raise ValueError("free_density requires a boolean and sweep_uv")
        endpoints = "observed_ends_m" in spec or "end_logs" in spec
        logs = ends = None
        if endpoints:
            if (group_data is None or name not in group_data or "observed_change_m" in spec
                    or not spec.get("free_density") or "delay_knots_s" not in spec):
                raise ValueError("observed_ends_m replaces observed_change_m in a density group")
            if "end_logs" in spec:
                if ("observed_ends_m" in spec or not isinstance(spec["end_logs"], dict)
                        or set(spec["end_logs"]) != {"start", "end"}):
                    raise ValueError("end_logs replaces observed_ends_m with start and end traces")
                logs = reduce_logs(windows, spec["end_logs"])
                ends = np.array([logs[key]["readings_m"] for key in ("start", "end")])
            else:
                ends = _array(spec["observed_ends_m"], (2, len(windows)), "observed_ends_m")
            observed = ends[1]-ends[0]
        if "observed_change_m" in spec:
            if not spec.get("free_density") or "delay_knots_s" not in spec:
                raise ValueError("observed_change_m requires free_density and delay_knots_s")
            observed = _array(spec["observed_change_m"], (len(windows),), "observed_change_m")
        divisions = spec.get("density_subdivisions", 1)
        if "density_subdivisions" in spec and ("density_cap" not in spec
                                               or type(divisions) is not int or divisions < 1):
            raise ValueError("density_subdivisions requires density_cap and a positive integer")
        if "density_cap" in spec:
            cap = float(_array(spec["density_cap"], (), "density_cap"))
            if cap < 1 or not (endpoints or "observed_change_m" in spec):
                raise ValueError("density_cap requires observed_change_m and a peak factor >= 1")
        if "sweep_uv" in spec and ("patch_m" not in spec or spec["sweep_uv"] is None
                                    or "slide_uv" in spec):
            raise ValueError("sweep_uv requires a patch and is separate from slide_uv")
        if "patch_m" in spec:
            if {"line_m", "normal", "point_m"} & spec.keys():
                raise ValueError("supply one point, line or patch per probe")
            row = patch_probe(spec["patch_m"], spec["tolerance_m"], structure["nodes_m"], faces,
                              response_uv=spec.get("response_uv"), slide_uv=spec.get("slide_uv"),
                              sweep_uv=spec.get("sweep_uv"),
                              free_density=spec.get("free_density", False), endpoints=endpoints)
            candidates = row["candidates"]
            row.update(frame=structure["frame"], axis=axis.tolist(), windows_s=windows.tolist())
        elif "line_m" in spec or "normal" in spec:
            if "point_m" in spec or not {"line_m", "normal"} <= spec.keys():
                raise ValueError("supply point_m or line_m with a plane normal")
            row = line_probe(spec["line_m"], spec["normal"], spec["tolerance_m"],
                             structure["nodes_m"], faces)
            candidates = row["candidates"]
            row.update(frame=structure["frame"], axis=axis.tolist(), windows_s=windows.tolist())
        else:
            point = _array(spec["point_m"], (3,), "point_m")
            candidates = []
            _, _, coverage = _project([point], structure["nodes_m"], faces, spec["tolerance_m"],
                                      candidates=candidates)
            row = dict(frame=structure["frame"], point_m=point.tolist(), axis=axis.tolist(),
                       windows_s=windows.tolist(), coverage=coverage, candidates=candidates)
        if logs is not None:
            row["end_logs"] = logs
        if "log" in spec:
            row["log"] = reduce_logs(windows, {name: spec["log"]})[name]
        tau, initial, lag_bounds, y0 = None, 0., False, 0.
        if "readout" in spec:
            options = spec["readout"]
            if (not isinstance(options, dict)
                    or set(options)-{"lag_bounds"} != {"tau_s", "initial_m"}):
                raise ValueError("supply probe readout tau_s and initial_m")
            tau, y0 = options["tau_s"], options["initial_m"]
            if (any(np.ndim(x) or np.asarray(x).dtype.kind not in "iuf" for x in (tau, y0))
                    or not 0 < tau < np.inf or not np.isfinite(y0)):
                raise ValueError("need a positive finite lag and finite initial reading")
            tau, y0 = float(tau), float(y0)
            lag_bounds = options.get("lag_bounds", False)
            if type(lag_bounds) is not bool:
                raise ValueError("lag_bounds requires a boolean")
            width = np.diff(windows)[:, 0]/tau
            initial = y0*np.exp(-windows[:, 0]/tau)*(-np.expm1(-width)/width)
            row["readout"] = dict(tau_s=tau, initial_m=y0)
        if candidates:
            # Modal integration depends only on timing and lag within
            # this history. Keep just the latest result for probe arrays.
            key = windows.tobytes(), tau, window_bounds
            if key != previous:
                gradients = np.zeros((*windows.shape, len(square))) if window_bounds else None
                raw, means = _means(windows, times, force, q, velocity, square, decay, tau, gradients)
                previous = key
            for candidate in candidates:
                shape = phi.reshape(-1, 3, len(square))[candidate["vertices"]]
                projection = np.einsum("i,j,ijk->k", candidate["weights"], axis, shape)
                predicted = means @ projection + initial
                if not np.isfinite(predicted).all():
                    raise ArithmeticError("nonfinite probe reading")
                if tau is not None:
                    candidate["unfiltered_m"] = (raw @ projection).tolist()
                candidate["predicted_m"] = predicted.tolist()
                if "sweep" in candidate:
                    from .base_probe_sweep import envelope, functionals, readings
                    path = candidate["sweep"]
                    readings(path, phi, axis, means, initial)
                    if (truncation or correction or "delay_knots_s" in spec
                            or "response_weight_controls" in path or "density_controls" in path):
                        shifts = delays if "delay_knots_s" in spec else np.array([0.])
                        points = functionals(path)
                        nominal = len(points)
                        if "response_weight_controls" in path:
                            points.extend(functionals(path, profile=True))
                        profiled = len(points)
                        if "density_controls" in path:
                            density = path["density_controls"]
                            points.extend(dict(vertices=path["vertices"], weights=w)
                                          for w in density["weights"])
                            points.extend(dict(vertices=path["vertices"], weights=w, difference=True)
                                          for w in density["differences"])
                        samples = _delay_samples(
                            shifts, points, windows, times, force, q, velocity,
                            square, decay, phi, axis, tau, y0,
                            tail if truncation or correction else None, correction,
                            motion_bounds=motion_bounds)
                        path["envelope"] = envelope(shifts, *(x[:nominal] for x in samples))
                        if profiled > nominal:
                            path["response_envelope"] = envelope(
                                shifts, *(x[nominal:profiled] for x in samples),
                                profile=(row["response_uv"], candidate["response_basis"]))
                        if len(points) > profiled:
                            path["density_envelope"] = envelope(
                                shifts, *(x[profiled:] for x in samples),
                                differences=len(density["differences"]))
                            if endpoints or "observed_change_m" in spec:
                                from .base_probe_sweep import fit_density
                                count = len(density["differences"])
                                path["density_fit"] = fit_density(
                                    shifts, *(x[-count:] for x in samples), observed)
                                if "density_cap" in spec:
                                    from .base_probe_cap import bounded_fit
                                    path["bounded_density_fit"] = bounded_fit(
                                        shifts, *(x[-count:] for x in samples), observed,
                                        density["triangles"], cap, divisions,
                                        path["density_fit"])
                                    if group_data is not None and name in group_data:
                                        from functools import partial

                                        rows = points[-count:]
                                        if endpoints:
                                            rows = [dict(vertices=path["vertices"], weights=w)
                                                    for pair in density["endpoint_weights"] for w in pair]
                                        basis = partial(
                                            _delay_samples, shifts, rows, windows, times, force, q, velocity,
                                            square, decay, phi, tau=tau, initial=y0,
                                            tail=tail if truncation or correction else None,
                                            correction=correction, motion_bounds=motion_bounds)
                                        selected = basis(axis) if endpoints else tuple(x[-count:] for x in samples)
                                        group_data[name] = (path, *selected, basis, ends)
                if "response_basis" in candidate:
                    candidate["response_range_m"] = sensitivity_range(
                        row["response_uv"], candidate["response_basis"], phi, axis, means, initial)
                    if fit:
                        candidate["response_fit"] = common_response(
                            row["response_uv"], candidate["response_basis"], row["log"]["readings_m"])
                        if "slide" in candidate:
                            slide = candidate["slide"]
                            local = phi.reshape(-1, 3, len(square))[slide["vertices"]]
                            change = np.einsum("i,j,ijk->k", slide["weight_change"], axis, local)
                            slide["change_m"] = (means @ change).tolist()
                            slide["fit"] = common_response(
                                row["response_uv"], candidate["response_basis"],
                                row["log"]["readings_m"], slide["change_m"])
                        if "delay_knots_s" in spec:
                            row["delay_knots_s"] = delays.tolist()
                            candidate.update(_fit_delays(
                                delays, row["response_uv"], candidate["response_basis"],
                                row["log"]["readings_m"], windows, times, force, q, velocity,
                                square, decay, phi, axis, tau, y0,
                                tail if truncation or correction else None, correction,
                                candidate.get("slide"), prediction))
                if window_bounds:
                    candidate["window_bounds"] = _window_bounds(
                        windows, times, force, square, decay, projection, gradients, tau, y0)
                if lag_bounds:
                    candidate["lag_bounds"] = _lag_bounds(windows, times, force, square,
                                                          decay, projection, y0)
                if truncation or correction:
                    candidate["truncation"] = _truncation(
                        windows, times, candidate, axis, len(phi)//3, tail,
                        window_bounds, lag_bounds, correction, tau)
                    if "response_basis" in candidate:
                        for point in candidate["response_basis"]:
                            point["truncation"] = _truncation(
                                windows, times, point, axis, len(phi)//3, tail,
                                False, False, correction, tau)
                        candidate["all_modes_response"] = mode_intervals(
                            row["response_uv"], candidate["response_basis"],
                            row["log"]["readings_m"] if fit else None)
                if "log" in row:
                    candidate["predicted_minus_log_m"] = (predicted-row["log"]["readings_m"]).tolist()
        results[name] = row
    return results
