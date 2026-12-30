"""Causal temperature transfer down a uniform fin with an insulated tip."""
import math

import numpy as np
from scipy.special import erfc, erfcx


def _moments(t, d, alpha, decay):
    """Cumulative mass and first moment of one Dirichlet boundary image."""
    m, p = np.zeros_like(t), np.zeros_like(t)
    active = t > 0
    age = t[active]
    x = d/(2*np.sqrt(alpha*age))
    y = np.sqrt(decay*age)
    base = np.exp(-x*x-y*y)
    early = .5*np.exp(-2*x*y)*erfc(x-y)
    late = .5*base*erfcx(x+y)
    m[active] = early+late
    # Avoid subtracting nearly equal transforms for very small loss.
    small = y < .01
    moment = np.empty_like(age)
    if np.any(~small):
        moment[~small] = (early[~small]-late[~small])*d/(2*math.sqrt(alpha*decay))
    z = x[small]
    term = z*np.exp(-z*z)/math.sqrt(math.pi)
    integral = erfc(z)
    series = np.zeros_like(z)
    for n in range(1, 5):
        integral = (term-z*z*integral)/(n-.5)
        series += integral*(-y[small]**2)**(n-1)/math.factorial(n-1)
    moment[small] = age[small]*series
    p[active] = moment
    return m, p


def _images(L, d, pairs):
    for j in range(pairs):
        for x in (2*j*L+d, (2*j+2)*L-d):
            yield x, (-1)**j


def _sampled(t, a, L, d, alpha, gamma, pairs, near_lag, clock):
    from scipy.signal import fftconvolve
    if type(clock) is not int or clock <= 0:
        raise ValueError("clock_Hz must be a positive integer")
    tick = np.rint(t*clock).astype(np.int64)
    if not np.array_equal(tick/clock, t) or not np.all(np.diff(tick) > 0):
        raise ValueError("times_s must be exact integer ticks divided by clock_Hz")
    grid = np.arange(int(tick[-1])+1)/clock
    mass, ramp = np.zeros_like(grid), np.zeros_like(grid)
    for x, sign in _images(L, d, pairs):
        m, p = _moments(grid, x, alpha, gamma)
        mass += sign*m
        ramp += sign*(grid*m-p)
    jumps = np.zeros_like(grid)
    jumps[tick[:-1]] = np.diff(np.diff(a)*clock/np.diff(tick), prepend=0.)
    result = a[0]*mass[tick]+fftconvolve(jumps, ramp+near_lag*mass)[tick]
    result[0] = 0.
    return result


def _direct(t, a, L, d, alpha, gamma, pairs, near_lag):
    slope = np.diff(a)/np.diff(t)
    right = a[1:]+near_lag*slope
    result = np.zeros_like(t)
    for i, end in enumerate(t):
        ages = end-t[:i+1]
        for x, sign in _images(L, d, pairs):
            m, p = _moments(ages, x, alpha, gamma)
            dm = -np.diff(m)
            result[i] += sign*(right[:i]@dm-slope[:i]@(-np.diff(p)-ages[1:]*dm))
    return result


def _lagged_mean(filtered, old, left, change, z):
    from ._grid_probes import _ramp

    ramp_mean = (.5-_ramp(z)/z if z >= .001 else
                 z*(1/6-z*(1/24-z*(1/120-z/720))))
    return filtered*old+left*_ramp(z)+change*ramp_mean


def _thermometer(t, a, L, d, alpha, gamma, u, initial_modes, ambient, field_error, boundary_error,
                 near_lag, slopes, *, lag_s, initial_K, modes=256, initial_error_K=0., width_m=0.):
    """Filter a continuous modal solution, lifting the steady boundary response."""
    from scipy.special import exprel
    from ._grid_probes import _cascade, _cascade_mean, _ramp

    if (not 0 < lag_s < math.inf or not math.isfinite(initial_K)
            or type(modes) is not int or modes < 1 or not 0 <= initial_error_K < math.inf):
        raise ValueError("check thermometer lag, initial temperature, error and mode count")
    if type(width_m) not in (float,int) or not 0 <= width_m < 2*min(d,L-d):
        raise ValueError("thermometer width_m needs a nonnegative span strictly inside the rod")
    beta = 1/lag_s
    mu = math.sqrt(gamma/alpha)
    steady = math.exp(-mu*d)*(1+math.exp(-2*mu*(L-d)))/(1+math.exp(-2*mu*L))
    if width_m and mu:
        # Integrate each decaying exponential starting at its nearest edge.
        scaled = mu*width_m
        steady = (math.exp(-mu*(d-width_m/2)) + math.exp(-mu*(2*L-d-width_m/2)))
        steady *= (-math.expm1(-scaled)/scaled if scaled else 1.)/(1+math.exp(-2*mu*L))
    q = (np.arange(modes)+.5)*math.pi/L
    rate = gamma+alpha*q*q
    weights = 2*alpha*q*np.sin(q*d)/(L*rate)
    if width_m:
        weights *= np.sinc(q*width_m/(2*math.pi))
    # Each normalized thermal mode minus a, and its zero-start filtered value.
    x = u*rate/(alpha*q*q)-a[0]
    y = np.zeros_like(x)
    filtered = 0.
    signal = (initial_K-ambient)*np.exp(-beta*t)
    widths = np.diff(t)
    decay_mean = np.exp(-beta*t[:-1])*exprel(-beta*widths)
    means = (initial_K-ambient)*decay_mean
    initial_q = (np.arange(len(initial_modes))+.5)*math.pi/L
    poles = gamma+alpha*initial_q**2
    amplitudes = initial_modes*np.sin(initial_q*d)
    if width_m:
        amplitudes *= np.sinc(initial_q*width_m/(2*math.pi))
    memory = np.zeros_like(initial_q)
    tail = np.zeros_like(t)
    first = (modes+.5)*math.pi/L
    jump = abs(u-a[0])+abs(u)*gamma/(alpha*first**2)
    absolute_factor = L**2/(math.pi**3*alpha*modes**2)
    factor = absolute_factor
    if first >= mu:
        # The positive prefactor q/(gamma+alpha*q²) decreases past mu.
        # Sum the spatial sines before bounding the temporal integral.
        rate0 = gamma+alpha*first**2
        nearest = d-width_m/2
        factor = min(factor, 2*alpha*first/(L*rate0**2*math.sin(math.pi*nearest/(2*L))))
    if width_m:
        # Integrating the sine replaces q by 1/width in the modal
        # prefactor and leaves a cosine difference at the two ends.
        # The resulting multiplier now decreases even below mu.
        edge_sum = sum(1/math.sin(math.pi*x/(2*L)) for x in (d-width_m/2,d+width_m/2))
        factor = min(factor, 2*alpha*edge_sum/(L*width_m*(gamma+alpha*first**2)**2))
    previous = slew = 0.
    for i, dt in enumerate(widths):
        if slopes is None:
            change = a[i+1]-a[i]
            slope = change/dt
        else:
            # Preserve the original derivative across exposure cuts even
            # when the interpolated endpoints round to the same float.
            slope = slopes[i]
            change = slope*dt
        # Inverse first-order response adds a constant to each open segment.
        # Its jumps change the lifting, never the material or sensor state.
        x -= near_lag*(slope-previous)
        previous = slope
        left = a[i]+near_lag*slope
        z = beta*dt
        # Average the driven cascade from its left states, before updating them.
        old, mixed, step = _cascade_mean(rate*dt, z)
        lifted = _lagged_mean(filtered, old, left, change, z)
        means[i] += steady*lifted+weights@(old*y+mixed*x-step*(slope/rate))
        if len(poles):
            free = np.exp(-poles*t[i])
            keep, feed, _ = _cascade_mean(poles*dt, z)
            means[i] += amplitudes@(keep*memory+feed*free)
            keep, feed, _ = _cascade(poles*dt, z)
            memory = keep*memory+feed*free
            signal[i+1] += amplitudes@memory
        old, mixed, step = _cascade(rate*dt, z)
        y = old*y+mixed*x-step*(slope/rate)
        x = np.exp(-rate*dt)*x-change*exprel(-rate*dt)
        filtered += (left-filtered)*(-math.expm1(-beta*dt))+change*_ramp(beta*dt)
        signal[i+1] += steady*filtered+weights@y
        slew = max(slew, abs(slope))
        tail[i+1] = (beta*jump+(1+2*near_lag*beta)*slew)*factor
    driven_mean = -np.expm1(-beta*t[:-1])+np.exp(-beta*t[:-1])*_ramp(beta*widths)
    mean_radius = (tail[1:]+initial_error_K*decay_mean
                   +(field_error+boundary_error)*driven_mean)
    radius = (tail+initial_error_K*np.exp(-beta*t)
              +(field_error+boundary_error)*(-np.expm1(-beta*t)))
    return dict(indicated_K=(ambient+signal).tolist(), modes=modes,
                interval_mean_K=(ambient+means).tolist(), interval_radius_K=mean_radius.tolist(),
                truncation_factor_s=factor, absolute_factor_s=absolute_factor,
                truncation_K=tail.tolist(), radius_K=radius.tolist())


def _ambient(t, room, L, d, alpha, gamma, count, thermometer):
    """Zero-end response to distributed heating gamma * room from zero state."""
    from scipy.special import exprel
    from ._grid_probes import _cascade, _cascade_mean, _ramp

    q = (np.arange(count)+.5)*math.pi/L
    rate = gamma+alpha*q*q
    weight = 2*gamma*np.sin(q*d)/(L*q*rate)
    sensor_weight = weight
    if thermometer and thermometer.get("width_m"):
        sensor_weight = weight*np.sinc(q*thermometer["width_m"]/(2*math.pi))
    field = np.zeros_like(t)
    signal = np.zeros_like(t)
    means = np.zeros(len(t)-1)
    # Subtract the instantaneous target from each unit-gain thermal mode.
    # Filter that residual separately from the common target.
    x = np.full_like(q, -room[0])
    y = np.zeros_like(q)
    filtered = 0.
    for i, dt in enumerate(np.diff(t)):
        change = room[i+1]-room[i]
        if thermometer is not None:
            z = dt/thermometer["lag_s"]
            slope = change/dt
            old, mixed, step = _cascade_mean(rate*dt, z)
            lifted = _lagged_mean(filtered, old, room[i], change, z)
            means[i] = sensor_weight@(lifted+old*y+mixed*x-step*(slope/rate))
            old, mixed, step = _cascade(rate*dt, z)
            y = old*y+mixed*x-step*(slope/rate)
            filtered += (room[i]-filtered)*(-math.expm1(-z))+change*_ramp(z)
            signal[i+1] = sensor_weight@(filtered+y)
        x = np.exp(-rate*dt)*x-change*exprel(-rate*dt)
        field[i+1] = weight@(room[i+1]+x)
    # The omitted unit-gain modes and their filters stay within the
    # running input maximum. Integrate the convex inverse-cube majorant.
    tail = np.maximum.accumulate(abs(room))*gamma*L**2/(alpha*math.pi**3*count**2)
    return field, signal, means, tail


def _indication_error(result, t, L, d, alpha, gamma, a, thermometer, error, start_error):
    """Bound a continuous indicated-input error without bounding its derivative."""
    def bounds(position):
        mu = math.sqrt(gamma/alpha)
        gain = math.exp(-mu*position)*(1+math.exp(-2*mu*(L-position)))/(1+math.exp(-2*mu*L))
        # Lossless peak majorants summed over both image sequences.
        k = math.pi/(2*L)
        peak = 6**1.5*math.exp(-1.5)/math.sqrt(4*math.pi)*alpha*(k/math.sin(k*position))**2
        mass = np.minimum(gain, peak*t)
        direct = (mass+2*a*peak)*error
        direct[0] = 0.
        return peak, mass, direct

    peak, mass, direct = bounds(d)

    def charge(target, key, values):
        target["indication_"+key] = values.tolist()
        target[key] = (np.asarray(target[key])+values).tolist()

    charge(result, "radius_K", direct)
    if thermometer is not None:
        if thermometer.get("width_m"):
            peak, mass, direct = bounds(d-thermometer["width_m"]/2)
            result["thermometer"]["indication_field_radius_K"] = direct.tolist()
        b = thermometer["lag_s"]
        # Filter the material bound, or commute the lag through the rod
        # and charge only the mismatch plus the uncancelled initial reading.
        filtered = direct*(-np.expm1(-t/b))
        mismatch = (mass+2*abs(a-b)*peak)*error + np.minimum(mass, b*peak)*start_error
        bound = np.minimum(filtered, mismatch)
        charge(result["thermometer"], "radius_K", bound)
        # Both bounds increase with time.
        charge(result["thermometer"], "interval_radius_K", bound[1:])


def _clock_cost(edges, density, values, errors, mean, radius, trigger, rate, speed):
    """Common affine clock, with endpoint and transport bounds."""
    jumps = -np.diff(density, prepend=0., append=0.)
    reach = trigger+rate*edges
    transport = speed*(abs(density)*np.diff(edges))@(.5*(reach[:-1]+reach[1:]))
    # Multiply the shifted average by (1+r) before integrating the
    # moving boundaries. Subtract the r times unshifted average term.
    offset = abs(jumps@values)+abs(jumps)@errors
    dilation = abs((jumps*edges)@values-mean)+abs(jumps*edges)@errors+radius
    remainder = .5*speed*(abs(jumps)@(reach**2))
    return min(transport, (trigger*offset+rate*dilation+remainder)/(1-rate))


def _contrasts(pairs, spans, grid, sensor, trigger, speed, rate):
    """Difference of two rectangular means on the same shifted history."""
    y = np.asarray(sensor["indicated_K"])
    errors = np.asarray(sensor["radius_K"])
    means = np.asarray(sensor["interval_mean_K"])
    radii = np.asarray(sensor["interval_radius_K"])
    out = []
    for pair in pairs:
        if (not isinstance(pair, list) or len(pair) != 2
                or any(type(i) is not int or not 0 <= i < len(spans) for i in pair)):
            raise ValueError("window_pairs entries must contain two valid zero-based indices")
        edges = np.unique(spans[pair])
        density = np.zeros(len(edges)-1)
        for index, sign in zip(pair, (1., -1.)):
            start, end = spans[index]
            i, j = np.searchsorted(edges, [start, end])
            density[i:j] += sign/(end-start)
        ids = np.searchsorted(grid, edges)
        mean = radius = 0.
        for weight, i, j in zip(density, ids[:-1], ids[1:]):
            if weight:
                weights = weight*np.diff(grid[i:j+1])
                mean += weights@(means[i:j]-y[ids[0]])
                radius += abs(weights)@radii[i:j]
        drift = _clock_cost(edges, density, y[ids]-y[ids[0]], errors[ids],
                            mean, radius, trigger, rate, speed)
        key = "clock_radius_K" if rate else "shift_radius_K"
        out.append(dict(windows=pair.copy(), difference_K=float(mean),
                        radius_K=float(radius+drift), **{key: float(drift)}))
    return out


def solve(times_s, boundary_K, length_m, position_m, diffusivity_m2_s, loss_per_s,
          ambient_K, initial_K, initial_modes_K=(), initial_error_K=0.,
          boundary_error_K=0., image_pairs=4, clock_Hz=None, thermometer=None,
          boundary_lag_s=0., ambient_modes=256, ambient_error_K=0.,
          indication_error_K=0., indication_start_error_K=None):
    """Read a fixed internal point at the knots of a linear boundary history."""
    t, a, modes = [np.asarray(x, float) for x in (times_s, boundary_K, initial_modes_K)]
    if (t.ndim != 1 or len(t) < 2 or t[0] != 0 or not np.all(np.diff(t) > 0)
            or a.shape != t.shape or modes.ndim != 1
            or not all(np.isfinite(x).all() for x in (t, a, modes))):
        raise ValueError("need finite vectors, increasing times from zero and matching temperatures")
    room = np.asarray(ambient_K, float)
    if (room.ndim and room.shape != t.shape or not np.isfinite(room).all()
            or type(ambient_modes) is not int or ambient_modes < 1):
        raise ValueError("need scalar ambient or one value per knot and positive ambient mode count")
    error = np.asarray(ambient_error_K, float)
    if (error.ndim and error.shape != t.shape) or not np.all((error >= 0) & np.isfinite(error)):
        raise ValueError("need nonnegative finite ambient error or one bound per knot")
    ambient_K = float(room.flat[0])
    L, d, alpha, gamma = length_m, position_m, diffusivity_m2_s, loss_per_s
    if (not 0 < d < L < math.inf or not 0 < alpha < math.inf or not 0 <= gamma < math.inf
            or not all(0 <= x < math.inf for x in (initial_error_K, boundary_error_K, boundary_lag_s))
            or not all(math.isfinite(x) for x in (ambient_K, initial_K))
            or type(image_pairs) is not int or image_pairs < 1):
        raise ValueError("check fin position, material, temperatures, error bounds and image count")
    if indication_start_error_K is None:
        indication_start_error_K = indication_error_K
    if not 0 <= indication_start_error_K <= indication_error_K < math.inf:
        raise ValueError("need finite indicated error covering the initial indication error")
    q = (np.arange(len(modes))+.5)*math.pi/L
    u = initial_K-ambient_K
    a = a-ambient_K
    args = t, a, L, d, alpha, gamma, image_pairs, boundary_lag_s
    boundary = _direct(*args) if clock_Hz is None else _sampled(*args, clock_Hz)
    uniform = np.ones_like(t)
    for x, sign in _images(L, d, image_pairs):
        uniform[1:] -= sign*erfc(x/(2*np.sqrt(alpha*t[1:])))
    # Bound absolute mass, not a signed series acting on changing data.
    tail = np.zeros_like(t)
    for x in (2*image_pairs*L+d, (2*image_pairs+2)*L-d):
        age = alpha*t[1:]
        tail[1:] += np.exp(-x*x/(4*age))/(-np.expm1(-L*(x+L)/age))
    decay = np.exp(-gamma*t)
    start = u*uniform
    for frequency, amplitude in zip(q, modes):
        start += amplitude*np.sin(frequency*d)*np.exp(-alpha*frequency**2*t)
    start *= decay
    correction = boundary_lag_s*np.diff(a)/np.diff(t)
    peak = np.maximum(abs(a[:-1]+correction), abs(a[1:]+correction))
    radius = (tail*(np.r_[0., np.maximum.accumulate(peak)]+abs(u)*decay)
              + boundary_error_K + initial_error_K*decay)
    result = dict(temperature_K=(ambient_K+boundary+start).tolist(),
                  boundary_rise_K=boundary.tolist(), initial_rise_K=start.tolist(),
                  radius_K=radius.tolist())
    windows = None
    if thermometer is not None:
        thermometer = dict(thermometer)
        windows = thermometer.pop("windows_s", None)
        pairs = thermometer.pop("window_pairs", None)
        if pairs is not None and (windows is None or not isinstance(pairs, list) or not pairs):
            raise ValueError("window_pairs requires windows_s and a nonempty pair list")
        trigger = thermometer.pop("window_shift_s", 0.)
        ppm = thermometer.pop("window_rate_ppm", 0.)
        if not 0 <= ppm < 1e6 or (ppm and windows is None):
            raise ValueError("window_rate_ppm needs windows and a rate in [0, 1000000)")
        rate = ppm*1e-6
        if not 0 <= trigger < math.inf or (trigger and windows is None):
            raise ValueError("window_shift_s requires windows and a finite nonnegative shift")

    def observe(result, t, a, room, error, slopes=None):
        if thermometer is not None:
            result["thermometer"] = _thermometer(t, a, L, d, alpha, gamma, u, modes, ambient_K,
                                                 initial_error_K, boundary_error_K, boundary_lag_s,
                                                 slopes, **thermometer)
        if room.ndim:
            field, signal, means, extra = _ambient(t, room-ambient_K, L, d, alpha, gamma,
                                                   ambient_modes, thermometer)
            result.update(ambient_rise_K=field.tolist(), ambient_truncation_K=extra.tolist(),
                          temperature_K=(np.asarray(result["temperature_K"])+field).tolist(),
                          radius_K=(np.asarray(result["radius_K"])+extra).tolist())
            if thermometer is not None:
                sensor = result["thermometer"]
                for key, increment in (("indicated_K", signal), ("interval_mean_K", means),
                                       ("truncation_K", extra), ("radius_K", extra),
                                       ("interval_radius_K", extra[1:])):
                    sensor[key] = (np.asarray(sensor[key])+increment).tolist()
        if np.any(error):
            # Positivity bounds any time-varying perturbation under the
            # interpolated envelope. The initial rod and sensor stay fixed.
            envelope = np.broadcast_to(error, t.shape)
            field, signal, means, extra = _ambient(t, envelope, L, d, alpha, gamma,
                                                   ambient_modes, thermometer)
            cap = np.maximum.accumulate(envelope)*(-np.expm1(-gamma*t))
            def add(target, key, values, end):
                allowance = np.clip(values+extra[end:], 0., cap[end:])
                target[key] = (np.asarray(target[key])+allowance).tolist()
                target["ambient_"+key] = allowance.tolist()
            add(result, "radius_K", field, 0)
            if thermometer is not None:
                sensor = result["thermometer"]
                add(sensor, "radius_K", signal, 0)
                add(sensor, "interval_radius_K", means, 1)
        if indication_error_K:
            _indication_error(result, t, L, d, alpha, gamma, boundary_lag_s, thermometer,
                              indication_error_K, indication_start_error_K)

    observe(result, t, a, room, error)
    if windows is not None:
        spans = np.asarray(windows, float)
        if (spans.ndim != 2 or spans.shape[1] != 2 or not len(spans)
                or not np.all((0 <= spans) & (spans <= t[-1]))
                or not np.all(spans[:, 0] < spans[:, 1])):
            raise ValueError("need increasing [start, end] windows inside the fin history")
        speed = 0.
        if trigger or rate:
            if (np.any(spans[:, 0]*(1-rate) < trigger)
                    or np.any(spans[:, 1]*(1+rate)+trigger > t[-1])):
                raise ValueError("shifted windows must stay inside the history")
            # Bound the entire material and sensor histories, including
            # off-grid physical boundary jumps and inverse-lag deviations.
            physical = np.r_[a[:-1]+correction, a[1:]+correction]
            initial_band = sum(abs(modes))+initial_error_K
            base = room-ambient_K
            indicated = result["thermometer"].get(
                "indication_field_radius_K", result.get("indication_radius_K", [0.]))[-1]
            low = min(min(physical)-boundary_error_K, u-initial_band, np.min(base-error))-indicated
            high = max(max(physical)+boundary_error_K, u+initial_band, np.max(base+error))+indicated
            sensor_start = thermometer["initial_K"]-ambient_K
            sensor_error = thermometer.get("initial_error_K", 0.)
            span = max(high, sensor_start+sensor_error)-min(low, sensor_start-sensor_error)
            speed = span/thermometer["lag_s"]
        grid = np.unique(np.r_[t, spans.ravel()])
        if len(grid) == len(t):
            sensor = result["thermometer"]
        else:
            # Only the continuous sensor requires extra cuts. Preserve both
            # the material FFT grid and the original interval outputs.
            extra = dict(temperature_K=np.zeros_like(grid), radius_K=np.zeros_like(grid))
            indices = np.searchsorted(t, grid[:-1], side="right")-1
            slopes = (np.diff(a)/np.diff(t))[indices]
            observe(extra, grid, np.interp(grid, t, a),
                    np.interp(grid, t, room) if room.ndim else room,
                    np.interp(grid, t, error) if error.ndim else error, slopes)
            sensor = extra["thermometer"]
        exposures = []
        for left, right in spans:
            i, j = np.searchsorted(grid, [left, right])
            weights = np.diff(grid[i:j+1])/(right-left)
            exposures.append(dict(start_s=float(left), end_s=float(right),
                                  mean_K=float(weights@sensor["interval_mean_K"][i:j]),
                                  radius_K=float(weights@sensor["interval_radius_K"][i:j])))
            if rate:
                row = exposures[-1]
                y = np.asarray(sensor["indicated_K"])[[i, j]]
                r = np.asarray(sensor["radius_K"])[[i, j]]
                cost = _clock_cost(np.array([left, right]), np.array([1/(right-left)]),
                                   y-y[0], r, row["mean_K"]-y[0], row["radius_K"], trigger, rate, speed)
                row.update(clock_radius_K=float(cost), window_shift_s=trigger, window_rate_ppm=ppm,
                           radius_K=float(row["radius_K"]+cost))
            elif trigger:
                y, r = sensor["indicated_K"], sensor["radius_K"]
                # Integrate the endpoint difference along a common time
                # shift. Its change is bounded by twice the speed.
                difference = abs(y[j]-y[i])+r[i]+r[j]
                cost = trigger*min(speed, span/(right-left),
                                   (difference+speed*trigger)/(right-left))
                row = exposures[-1]
                row.update(shift_radius_K=float(cost), window_shift_s=trigger,
                           radius_K=float(row["radius_K"]+cost))
        result["thermometer"]["windows"] = exposures
        if pairs is not None:
            result["thermometer"]["contrasts"] = _contrasts(pairs, spans, grid, sensor, trigger, speed, rate)
    return result
