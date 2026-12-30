"""Intersect calibration, independent fraction and offset observations and timed pulses."""
import argparse
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations
import json
from math import isqrt

from os_physics.panel_partition import _range
from .panel_clock import kernel
from .panel_common_calibration import rebuild
from .panel_common_pulse import columns
from .panel_fraction_readout import CHANNELS, constraints
from .panel_followup import direct_rise
from .panel_heater_spill import bead_compliance, energy_lines, patch_limits, spill_cost, spill_levels
from .panel_shared_spill import shared_margin
from .panel_many import dot, optimize
from .panel_sample_design import energy_boundary, holdout_margin, indispensable, observed_holdout


@lru_cache(maxsize=128)
def _delayed(fit_json, times, jump):
    """Cache full model inputs across offset and sampling budget sweeps."""
    fit = json.loads(fit_json)
    return [direct_rise(fit, t-jump) if t > jump else 0. for t in times]


def _mean(left, right):
    return [(F(a)+F(b))/2 for a, b in zip(left, right, strict=True)]


def _paths(fit, lag, spread):
    if not 0 <= spread <= lag < float("inf") or not lag+spread < float("inf"):
        raise ValueError("both lag paths must be finite and nonnegative")
    return [dict(fit, lag_s=t) for t in (lag-spread, lag+spread)]


def _mixed_table(fit, spread):
    fast, slow = map(rebuild, _paths(fit, fit["lag_s"], spread))
    return {k: _mean(fast[k], slow[k]) for k in fast}


@lru_cache(maxsize=16)
def _mixed_steps(fit_json, lag, spread, times, jump, cutoff):
    fit = json.loads(fit_json)
    paths = _paths(fit, lag, spread)
    rise = kernel(fit)

    def step(delay):
        return _mean(*([rise(path, t-delay) if t > delay else 0. for t in times]
                       for path in paths))
    return dict(step_K=step(0.), delayed_K=[step(jump), step(cutoff)])


def calibration_slopes(contrast):
    """Whole K/s ceilings for the ideal half-depth calibration histories."""
    c = F(contrast)
    if abs(c) > 1:
        raise ValueError("depth contrast must lie in [-1, 1]")
    # In unit coordinates the bottom film in series with the plate
    # contributes at least 1/20 W/K per unit top area. Add the local
    # film or bead conductance for the clamped solid problem.
    axial = F(1, 20)
    g = [1-c, 1+c]
    contact = sum(F(1, 10)*h*h/(axial+h) for h in g)
    # Squared signed flux integrates to 1/3 on the whole face and
    # to 91/1500 on the half-depth patch. Each half gets equal weight.
    patch = F(91, 1500)
    uncovered = (F(1, 3)-patch)/(axial+F(1, 10))
    covered = sum(patch/2/(axial+h) for h in g)
    capacity = F(41, 20000)

    def ceiling(load, direct):
        # Bound the variation of the equivalent bead load by the
        # geometric mean of the two clamped static quadratic forms.
        square = contact*load
        n = isqrt(square//(capacity**2))
        while n*capacity < direct or (n*capacity-direct)**2 < square:
            n += 1
        return n

    return dict(solid=ceiling(uncovered+covered, 0), bead=ceiling(uncovered, F(1, 10)),
                rejected=ceiling(uncovered, 0))


def pulse_steps(record, i, timing, spread_s=0.):
    """Return the start, selected jump and cutoff terms actually used in a fit."""
    lag, jump, cutoff = (timing[k] for k in ("lag_s", "jump_s", "cutoff_s"))
    pulse = record["pulse"]
    times, span = tuple(pulse["times_s"]), pulse["jump_s"][i]
    fit = json.dumps(dict(record["fits"][i], lag_s=lag))
    if spread_s:
        return _mixed_steps(fit, lag, spread_s, times, jump, cutoff), 0
    r = next((t for t in pulse["endpoints"][i]
              if t["lag_s"] == lag and t["off_s"] == cutoff), None)
    if r is None:
        # An interior lag changes all three terms, even the cold start.
        return dict(step_K=_delayed(fit, times, 0.),
                    delayed_K=[_delayed(fit, times, jump), _delayed(fit, times, cutoff)]), 0
    if jump in span:
        return r, span.index(jump)
    delayed = _delayed(fit, times, jump)
    return dict(r, delayed_K=[delayed, r["delayed_K"][-1]]), 0


def spread_cost(lag_floor, spread, radius):
    """Equivalent delay bound for symmetric exponential pairs, in seconds."""
    lag, d, e = map(F, (lag_floor, spread, radius))
    if min(d, e) < 0:
        raise ValueError("nonnegative half separation and uncertainty required")
    # Direct coupling always costs at most e. Away from zero lag use
    # cancellation between the two paths, |g''(tau)| <= (9/8) L/tau.
    shortest = lag-d-e
    return e if shortest <= 0 else min(e, F(9, 16)*e*(2*d+e)/shortest)


def neighborhood(deficit, relative, cap, lag_s, off_s, jump_s, sample_s, step_K):
    """Spend a nominal minimax gap on possible shifts in both hypotheses."""
    lag, off, jump, sample, error = map(F, (lag_s, off_s, jump_s, sample_s, step_K))
    if not 0 <= relative < 1 or min(lag, off, jump, sample, error, cap) < 0:
        raise ValueError("neighborhood radii must be nonnegative")
    gain, slope = 1+F(relative), F(2000, 41)
    # A causal lagged pulse is E[pulse(t-lag*X)] with X unit exponential.
    # The pulse is M*gain Lipschitz, and E[X] = 1. A jump delay affects
    # only the middle term, whose absolute coefficient is bounded by cap.
    time_cost = slope*(gain*(lag+off+sample)+min(F(cap), 2*F(relative))*jump)
    step_cost = 2*gain*error
    remaining = F(deficit)-time_cost-step_cost
    return dict(radii=[lag_s, off_s, jump_s, sample_s, step_K],
                time_cost_K=_range([time_cost]), step_cost_K=_range([step_cost]),
                remaining_K=_range([remaining]), conditionally_separated=remaining > 0)


def clock_displacement(a, b, rate, drift):
    """Integral of the rate error envelope rate + drift*t over either orientation."""
    a, b, rate, drift = map(F, (a, b, rate, drift))
    if min(rate, drift) < 0 or (drift and min(a, b) < 0) or rate+drift*max(a, b) >= 1:
        raise ValueError("clock must remain increasing throughout the experiment")
    return abs(a-b)*(rate+drift*(a+b)/2)


def attenuation(earliest, longest, compliance):
    """Normalized time and lag slope ceilings of a collocated filtered step."""
    # The modal time constants have weighted mean <= C_bead*compliance.
    # Use exp(-a/tau) <= tau/(tau+a) and concavity in tau.
    mean = F(41, 20000)*F(compliance)
    if mean <= 0 or longest < 0:
        raise ValueError("positive compliance and nonnegative lag required")
    value = moment = F(1)
    for x in range(1, 9):
        age = F(earliest)-x*F(longest)
        if age <= 0:
            break
        # For X <= x the unfiltered derivative loses at least this
        # fraction of its initial ceiling. Bound the remaining tail by 1.
        reduction = age/(mean+age)
        tail = F(1000, 2718)**x
        value = min(value, 1-reduction*(1-tail))
        moment = min(moment, 1-reduction*(1-(1+x)*tail))
    return value, moment


def causal_costs(times, timing, relative, cap, radii, shortest, clock_rate=0., clock_drift=0.,
                 direct_contrast=None):
    """Costs in K, using only the visible part of each delayed step."""
    lag, off, jump, sample, error = map(F, radii)
    gain, delta = 1+F(relative), min(F(cap), 2*F(relative))

    def moments(age):
        if age <= 0:
            return 0, 0
        if shortest <= 0 or age >= 32*shortest:
            return 1, 1
        # Unit exponential X. Bound P(X<=z) and E[X 1(X<=z)]
        # using exp(-z) >= (1-z/32)^32 and round upper costs up.
        z = age/F(shortest)
        tail = (1-z/32)**32
        scale = 10**9
        return tuple(1-F((weight*tail*scale)//1, scale) for weight in (1, 1+z))

    if not 0 <= clock_rate < 1:
        raise ValueError("relative clock rate radius must lie in [0,1)")
    rate = F(clock_rate)
    out = []
    for t in times:
        # First scale all nominal ages together, then spend independent
        # residuals in physical seconds. A negative age remains causal
        # until a residual shift carries it past the event.
        def latest_age(onset):
            age = F(t)-F(onset)
            return age+clock_displacement(t, onset, rate, clock_drift)+sample

        latest = latest_age(0)
        visible, moment = moments(latest)
        switched = latest_age(timing["jump_s"])+jump
        ended = latest_age(timing["cutoff_s"])+off
        jump_factor, off_factor = moments(switched)[0], moments(ended)[0]
        shift_factor = visible
        if direct_contrast is not None:
            compliance = bead_compliance(direct_contrast)
            longest = 2*F(timing["lag_s"])-F(shortest)

            def slopes(onset, residual):
                age = F(t)-F(onset)-clock_displacement(t, onset, rate, clock_drift)-sample-residual
                return attenuation(age, longest, compliance)

            factors = [slopes(0, 0), slopes(timing["jump_s"], jump),
                       slopes(timing["cutoff_s"], off)]
            # Apply the age bounds to each term before using the sign
            # groups. Unseen delayed steps cannot dominate the maximum.
            visibility = [moments(age) for age in (latest, switched, ended)]
            time, delayed = zip(*[(min(a, v), min(b, w))
                                  for (a, b), (v, w) in zip(factors, visibility, strict=True)])
            shift_factor, moment = max(time), max(delayed)
            jump_factor, off_factor = time[1:]
        motion = gain*(lag*moment+sample*shift_factor+off*off_factor)
        motion += delta*jump*jump_factor
        # A clock increment at u affects the prefix of events at or
        # before u. In any prefix each sign has total weight <= gain.
        motion += gain*clock_displacement(0, max(0, F(t)), rate, clock_drift)*visible
        step_weight = min(2*gain, gain+delta*(switched > 0)+gain*(ended > 0))
        out.append(F(2000, 41)*motion+error*step_weight)
    return out


def static_products(contrast):
    """Whole K upper bounds for products of static load and output dual norms."""
    c = F(contrast)
    if abs(c) > 1:
        raise ValueError("depth contrast must lie in [-1, 1]")
    # Drop lateral gradients, bound the axial energy by the series
    # conductance, then eliminate the face independently at each point.
    g = (1-c, 1+c)
    axial = F(1, 20)
    compliance = bead_compliance(c)
    patch = F(91, 1500)
    outside = (F(1, 3)-patch)/F(3, 20)
    inside = sum(patch/2/(h+axial) for h in g)
    transmitted = sum(h/(h+axial)/20 for h in g)
    loads = dict(solid=outside+inside+compliance*transmitted**2,
                 bead=outside+compliance/100, rejected=outside)

    def ceiling(square):
        floor = isqrt(square//1)
        return floor+int(floor**2 < square)

    return {key: ceiling(compliance*v) for key, v in loads.items()}


def calibration_clock_errors(fits, rate, *, log_time=False, drift=0.):
    """Column radii for one rate error acting on both calibration pulses."""
    if not 0 <= rate < 1:
        raise ValueError("relative clock radius must lie in [0,1)")
    # Both the final and delayed ages scale on cooling. Step slopes
    # can have either sign for the mixed-sign spatial heater.
    durations = dict(switch=(F(.1),), final=(F(.2), F(.1)),
                     short=(F(.02),), cooling=(F(.04), F(.02)))
    errors = []
    for fit in fits:
        slopes = calibration_slopes(fit["depth_contrast"])
        products = static_products(fit["depth_contrast"]) if log_time else None

        def term(channel, t, end):
            shift = clock_displacement(end-t, end, rate, drift)
            relative = shift/t
            linear = shift*slopes[channel]
            if products is None:
                return linear
            # The scaled gamma(2) density peaks at 4/e². Use
            # |log(1 +/- r)| <= r/(1-r) and e > 2.718.
            bound = products[channel]*4/F(2718, 1000)**2*relative/(1-relative)
            return min(linear, bound)

        errors.append({k: [sum(term(c, t, times[0]) for t in times) for c in ("solid", "bead", "rejected")]
                       for k, times in durations.items()})
    return errors


def joint(cal, records, offset, *, reserve=0., sample_s=0., jump=.01,
          channels=tuple(CHANNELS), channel_scales=None, jumps=None, step_K=0.,
          lag_position=(1., -1.), off_position=(1., -1.), neighborhood_radii=None,
          calibration_step_K=0., spread_s=0., spread_uncertainty=None, fraction_allowance=None,
          causal=False, clock_rate=0., shared_clock=False, log_time=False, clock_drift=0.,
          direct_decay=False, spill_fraction=0., spill_peak_W_m2=None, sample_design=False,
          spill_rms_W_m2=None, spill_imbalance_W=None, holdout_s=None, observations_K=None,
          spill_energy_J=None, energy_limit=False, spill_windows=None, shared_spill=None,
          retained_sets=None, pair_controls=False):
    x, y = records
    if any("pulse" not in d for d in records):
        return dict(unresolved="missing follow-up")
    p = x["pulse"]
    for key in ("timestamp_s", "clock_s", "jitter_s"):
        if x[key] != y[key]:
            raise ValueError("different clocks")
    for key in ("cap", "relative", "times_s", "allowance_K", "lag_drift_s", "jump_s"):
        if p[key] != y["pulse"][key]:
            raise ValueError("different pulse settings")
    if any(cal[key] != d[key] for d in records for key in ("allowance_K", "observations_K")):
        raise ValueError("different calibration observations")
    if sample_s < 0 or not 0 <= p["relative"] < 1 or min(p["cap"], p["allowance_K"]) < 0:
        raise ValueError("check pulse allowances")
    if not 0 <= step_K < float("inf"):
        raise ValueError("nonnegative finite step allowance required")
    if jumps is None:
        jumps = (jump, jump)
    if len(jumps) != 2:
        raise ValueError("specify one jump per hypothesis")
    for pair in (lag_position, off_position):
        if len(pair) != 2 or not all(-1 <= v <= 1 for v in pair):
            raise ValueError("positions must lie in [-1, 1] for both hypotheses")
    if not 0 <= x["jitter_s"] < x["timestamp_s"] or not 0 <= p["lag_drift_s"]:
        raise ValueError("check timing ranges")
    if not 0 <= calibration_step_K < float("inf") or (calibration_step_K and neighborhood_radii is None):
        raise ValueError("calibration uncertainty needs nonnegative radius and neighborhood")
    if neighborhood_radii is not None:
        if reserve or sample_s or step_K:
            raise ValueError("neighborhood needs a nominal fit without reserves")
        if len(neighborhood_radii) != 5 or not all(0 <= v < float("inf") for v in neighborhood_radii):
            raise ValueError("five finite nonnegative radii required")

    if spread_uncertainty is not None:
        if (neighborhood_radii is None or len(spread_uncertainty) != 2
                or not all(0 <= v < float("inf") for v in spread_uncertainty)):
            raise ValueError("spread uncertainty requires neighborhood, radius and calibration slope")

    if not 0 <= clock_rate < 1 or (clock_rate and not causal):
        raise ValueError("relative clock rate radius in [0,1) requires causal costs")
    if causal and neighborhood_radii is None:
        raise ValueError("causal costs require a neighborhood")
    if fraction_allowance is not None and (offset is None or not 0 <= fraction_allowance < float("inf")):
        raise ValueError("a fixed fraction radius needs a given offset and nonnegative finite radius")

    if not 0 <= clock_drift < float("inf") or (clock_drift and not causal):
        raise ValueError("nonnegative finite clock drift requires causal costs")
    if not 0 <= spill_fraction <= 1 or (spill_fraction and not causal):
        raise ValueError("spill fraction in [0,1] requires causal costs")
    if spill_peak_W_m2 is not None and (not spill_fraction or not 5000 <= spill_peak_W_m2 < float("inf")):
        raise ValueError("peak flux requires positive spill and at least 5000 W/m² at full relocation")
    if spill_energy_J is not None and (not spill_fraction or not 0 <= spill_energy_J < float("inf")):
        raise ValueError("relocated energy requires a positive spill limit and finite nonnegative joules")
    if energy_limit and (not spill_fraction or fraction_allowance is None):
        raise ValueError("energy limit requires positive spill and a fixed split radius")
    if spill_windows is not None:
        if not spill_fraction:
            raise ValueError("relocation windows require a positive spill limit")
        spill_windows = tuple(map(tuple, spill_windows))
        spill_levels(0, 0, spill_windows)
    if retained_sets is not None and shared_spill is None:
        raise ValueError("retained comparisons need shared energy")
    if shared_spill is not None and (not spill_windows or not spill_energy_J
                                     or fraction_allowance is None):
        raise ValueError("shared spill requires windows, positive energy and fixed split radius")
    shape = (spill_peak_W_m2, spill_rms_W_m2, spill_imbalance_W)
    if any(v is not None for v in shape[1:]):
        if spill_peak_W_m2 is None:
            raise ValueError("shape constraints require a peak flux")
        patch_limits(0., *shape)
    if observations_K is not None:
        if holdout_s is not None:
            raise ValueError("observed times already specify the holdout")
        holdout_s = tuple(observations_K)
    if pair_controls and (shared_spill is None or holdout_s is None):
        raise ValueError("pair controls need shared energy and a holdout")
    if (sample_design or holdout_s is not None) and (fraction_allowance is None or not causal):
        raise ValueError("sample design requires fixed split radius and causal costs")
    if direct_decay and not causal:
        raise ValueError("direct decay requires causal costs")
    if log_time and not shared_clock:
        raise ValueError("log-time bound requires shared calibration clock")
    if shared_clock and set(cal["observations_K"]) != {"switch", "final", "short", "cooling"}:
        raise ValueError("shared clock requires the two standard calibration pulses")

    def calibration_rows(data, errors=None):
        return [(v[:-1]+[0]*4+v[-1:], rhs)
                for v, rhs in constraints(data, 0 if offset is None else offset, channels, reserve,
                                          .0005, minimize_offset=offset is None, column_errors=errors,
                                          channel_scales=channel_scales)]

    nominal = cal["tables_K"]
    if spread_s:
        # One symmetric pair of readout paths for both experiments. Keep
        # the nominal observations but recompute every source column.
        try:
            cal = dict(cal, tables_K=[[_mixed_table(d["fits"][i], spread_s)
                                      for d in records] for i in range(2)])
        except ArithmeticError as exc:
            return dict(unresolved=str(exc), spread_s=spread_s)
    rows = calibration_rows(cal)
    calibration_count = len(rows)
    rel = F(p["relative"])
    predictions, selected = [], []
    for i in range(2):
        lag = x["fits"][i]["lag_s"]+lag_position[i]*p["lag_drift_s"]
        cutoff = x["timestamp_s"]+off_position[i]*x["jitter_s"]
        if not 0 <= lag < float("inf"):
            raise ValueError("invalid sensor lag")
        if abs(F(cutoff)-F(x["timestamp_s"])) > F(x["clock_s"]):
            return dict(unresolved="clock incompatible")
        jump = jumps[i]
        span = p["jump_s"][i]
        if not 0 <= min(span) <= jump <= max(span) <= cutoff:
            raise ValueError("jump outside the recorded time cell")
        selected.append(dict(lag_s=lag, cutoff_s=cutoff, jump_s=jump))
        k = 6+2*i
        for s in (-1, 1):
            for index in (k, k+1):
                v = [0]*11
                v[index] = s
                rows.append((v, s+rel))
            v = [0]*11
            v[k:k+2] = [s, -s]
            rows.append((v, F(p["cap"])))
        for j, record in enumerate(records):
            f = record["fits"][i]
            if any(f[key] != x["fits"][i][key] for key in ("lag_s", "wire_J_K", "depth_contrast")):
                raise ValueError("different hypotheses")
            if rebuild(f) != nominal[i][j]:
                raise ValueError("regenerate calibration tables on the same grids")
            try:
                r, index = pulse_steps(record, i, selected[-1], spread_s)
            except ArithmeticError as exc:
                return dict(unresolved=str(exc), selected=selected)
            matrix = []
            for (a, b), _ in zip(columns(r, index), p["times_s"], strict=True):
                v = [0]*11
                v[k:k+2] = [a, b]
                v[3*i+2] = 1
                matrix.append(v)
            predictions.append(matrix)
    # Each step slope lies in [0,M]. Positive and negative coefficients
    # both sum in magnitude to max(a,b). A common time shift of the three
    # terms in a pulse therefore costs at most M max(a,b) per second.
    penalty = F(sample_s)*F(2000, 41)*(1+rel)
    # |a|+|b-a|+|b| = 2 max(a,b) for nonnegative gains.
    kernel = 2*(1+rel)*F(step_K)
    radius = F(p["allowance_K"])-penalty-kernel
    fixed_count = len(rows)
    for left, right in permutations(predictions, 2):
        for a, b in zip(left, right, strict=True):
            rows.append(([l-r for l, r in zip(a, b, strict=True)], 2*radius))
    solution = optimize(rows, 128) if fraction_allowance is None else None
    result = dict(offset_K=offset, reserve_K=reserve, channels=list(channels), sample_s=sample_s,
                  sample_penalty_K=_range([penalty]), selected=selected,
                  step_K=step_K, kernel_penalty_K=_range([kernel]))
    if channel_scales is not None:
        result["channel_scales"] = list(channel_scales)
    if spread_s:
        result["spread_s"] = spread_s
    if solution is None:
        # The final variable now represents pulse radius. Substitute a
        # specified split radius into the former objective rows, or drop
        # those rows when no independent radius was specified.
        def fixed_rows(data):
            if fraction_allowance is None:
                return [(v, rhs) for v, rhs in data if not v[-1]]
            return [(v[:-1]+[0], rhs-v[-1]*F(fraction_allowance)) for v, rhs in data]

        if fraction_allowance is not None:
            result["fraction_allowance"] = fraction_allowance
        fixed = fixed_rows(rows[:fixed_count])
        widths = [(v[:-1]+[-2], 0) for v, _ in rows[fixed_count:]]
        phase = optimize(fixed+widths, 128)
        if phase is not None:
            cost = phase[-1]
            result.update(minimum_pulse_radius_K=_range([cost]),
                          pulse_deficit_K=_range([cost-radius]),
                          budget_incompatible=cost > radius)
            if fraction_allowance is not None:
                # A witness at the minimum required pulse radius can
                # still exceed the originally allowed pulse error.
                result["at_minimum_radius"] = witness(phase, predictions)
            if neighborhood_radii is not None:
                # Nonnegative split weights sum to one. Each pure column
                # may move by e, so every possible calibration fit lies
                # within the original reading interval expanded by e.
                expansion = F(calibration_step_K)
                pulse_cost = F(0)
                details = {}
                if spread_uncertainty is not None:
                    width, slope = spread_uncertainty
                    initial = min(F(f["lag_s"]) for f in x["fits"])
                    floor = min(F(r["lag_s"]) for r in selected)-F(neighborhood_radii[0])
                    extra = F(slope)*spread_cost(initial, spread_s, width)
                    expansion += extra
                    pulse_cost = F(2000, 41)*(1+rel)*spread_cost(floor, spread_s, width)
                    details = dict(spread_radius_s=width, calibration_slope_K_s=slope,
                                   calibration_spread_K=_range([extra]),
                                   pulse_spread_K=_range([pulse_cost]))
                errors = None
                if shared_clock:
                    errors = calibration_clock_errors(x["fits"], clock_rate, log_time=log_time,
                                                      drift=clock_drift)
                    if log_time:
                        details["log_time"] = True
                    details["calibration_clock_K"] = [
                        {k: [_range([v]) for v in values] for k, values in table.items()}
                        for table in errors]
                relaxed = rows[:fixed_count]
                if expansion or shared_clock:
                    enlarged = dict(cal, allowance_K=F(cal["allowance_K"])+expansion)
                    relaxed = calibration_rows(enlarged, errors)+rows[calibration_count:fixed_count]
                    fixed = fixed_rows(relaxed)
                    phase = optimize(fixed+widths, 128)
                if clock_drift:
                    details.update(clock_rate=clock_rate, clock_drift_per_s=clock_drift)
                spill = F(0)
                if spill_fraction:
                    cutoff = max(F(row["cutoff_s"]) for row in selected)
                    duration = cutoff+clock_displacement(0, cutoff, clock_rate, clock_drift)
                    duration += F(neighborhood_radii[1])
                    spill = max(spill_cost(f["depth_contrast"], duration, 1+rel, spill_fraction,
                                           *shape, energy_J=spill_energy_J, windows=spill_windows)
                                for f in x["fits"])
                    details.update(spill_fraction=spill_fraction, spill_cost_K=_range([spill]))
                    if spill_energy_J is not None:
                        details.update(spill_energy_J=spill_energy_J)
                    if spill_windows is not None:
                        details.update(spill_windows=spill_windows)
                    if spill_peak_W_m2 is not None:
                        details.update(spill_peak_W_m2=spill_peak_W_m2, spill_rms_W_m2=spill_rms_W_m2,
                                       spill_imbalance_W=spill_imbalance_W)
                        details.update(patch_endpoints=[
                            [dict(lower_W=_range([a]), upper_W=_range([b]), energy_W_K=_range([d]))
                             for a, b, d in patch_limits(f["depth_contrast"], *shape)]
                            for f in x["fits"]])
                if phase is None:
                    result["neighborhood"] = dict(calibration_step_K=calibration_step_K,
                                                  unresolved="no verified expanded basis", **details)
                else:
                    gap = phase[-1]-radius
                    last = max([0, *map(F, p["times_s"])])
                    clock_cost = F(2000, 41)*(1+rel)*clock_displacement(0, last, clock_rate, clock_drift)
                    if clock_rate or clock_drift:
                        details.update(clock_rate=clock_rate, clock_cost_K=_range([clock_cost]))
                    bound = neighborhood(gap-pulse_cost-clock_cost-spill, rel, p["cap"], *neighborhood_radii)
                    result["neighborhood"] = dict(bound, calibration_step_K=calibration_step_K,
                                                  expanded_deficit_K=_range([gap]), **details)
                if causal:
                    costs, envelopes = [], []
                    ages, spills = [[], []], [[], []]
                    for i, timing in enumerate(selected):
                        shortest = F(timing["lag_s"])-F(neighborhood_radii[0])-F(spread_s)
                        if spread_uncertainty is not None:
                            shortest -= F(spread_uncertainty[0])
                        contrast = x["fits"][i]["depth_contrast"] if direct_decay else None
                        costs.append(causal_costs(p["times_s"], timing, rel, p["cap"],
                                                  neighborhood_radii, shortest, clock_rate, clock_drift,
                                                  direct_contrast=contrast))
                        if spill_fraction:
                            envelopes.append([])
                            cutoff = F(timing["cutoff_s"])
                            duration = cutoff+clock_displacement(0, cutoff, clock_rate, clock_drift)
                            duration += F(neighborhood_radii[1])
                            for j, t in enumerate(p["times_s"]):
                                latest = F(t)+clock_displacement(0, t, clock_rate, clock_drift)
                                latest += F(neighborhood_radii[3])
                                age = max(0, min(duration, latest))
                                if energy_limit:
                                    lines = energy_lines(x["fits"][i]["depth_contrast"], age,
                                                         1+rel, spill_fraction, *shape,
                                                         windows=spill_windows)
                                    base = costs[-1][j]+radius+pulse_cost
                                    envelopes[-1].append([(base+b, m) for b, m in lines])
                                ages[i].append(age)
                                value = spill_cost(x["fits"][i]["depth_contrast"], age,
                                                   1+rel, spill_fraction, *shape,
                                                   energy_J=spill_energy_J, windows=spill_windows)
                                spills[i].append(value)
                                costs[-1][j] += value
                    # Match prediction order: two grids per hypothesis.
                    sums = [a+b for left, right in permutations([c for c in costs for _ in records], 2)
                            for a, b in zip(left, right, strict=True)]
                    adjusted = [(v, s) for (v, _), s in zip(widths, sums, strict=True)]
                    trial = optimize(fixed+adjusted, 128)
                    local = dict(costs_K=[[_range([c]) for c in row] for row in costs])
                    if direct_decay:
                        local["direct_decay"] = True
                    if trial is None:
                        local["unresolved"] = "no verified causal basis"
                    else:
                        remaining = trial[-1]-radius-pulse_cost
                        local.update(remaining_K=_range([remaining]),
                                     conditionally_separated=remaining > 0)
                    if fraction_allowance is not None:
                        # Restore the split objective. Each nominal prediction
                        # gets the original reading allowance plus its own
                        # causal perturbation and the common spread cost.
                        split_rows = [(v[:-1]+[0], rhs+2*(radius+pulse_cost))
                                      for v, rhs in adjusted]
                        if shared_spill is not None:
                            inputs = (fixed, split_rows, p["times_s"], ages, spills,
                                      (1+rel)*F(spill_fraction), spill_windows,
                                      spill_energy_J, shared_spill)
                            local["shared_spill"] = shared_margin(*inputs)
                            if pair_controls:
                                local["pair_controls"] = {
                                    key: shared_margin(*inputs, holdout_s, retained_only=True, pairs=key)
                                    for key in ("all", "same_grid", "same_hypothesis", "either")}
                            if retained_sets is not None:
                                times = set(p["times_s"])
                                local["retained_comparisons"] = []
                                for subset in retained_sets:
                                    keep = set(subset)
                                    if not keep or not keep < times:
                                        raise ValueError("expected a nonempty proper subset of times")
                                    fit = shared_margin(*inputs, times-keep, retained_only=True)
                                    local["retained_comparisons"].append(dict(fit, retained_s=sorted(keep)))
                            if holdout_s is not None:
                                local["shared_holdout"] = shared_margin(*inputs, holdout_s)
                        boundary = optimize(relaxed+split_rows, 128)
                        if boundary is None:
                            local["split_boundary"] = dict(unresolved="no verified split optimum")
                        else:
                            local["split_boundary"] = dict(
                                minimum_outer_radius=_range([boundary[-1]]),
                                exact_radius=str(boundary[-1]),
                                below_boundary=F(fraction_allowance) < boundary[-1])
                        if energy_limit:
                            lines = [row for row in envelopes for _ in records]
                            local["energy_boundary"] = energy_boundary(fixed, predictions, lines, p["times_s"])
                            if holdout_s is not None:
                                local["retained_boundary"] = energy_boundary(
                                    fixed, predictions, lines, p["times_s"], holdout_s)
                        if holdout_s is not None:
                            local["holdout"] = holdout_margin(
                                fixed, split_rows, p["times_s"], holdout_s)
                        if observations_K is not None:
                            radii = [[radius+pulse_cost+c for c in row] for row in costs]
                            if shared_spill is not None:
                                local["shared_observed_holdout"] = shared_margin(
                                    *inputs, holdout_s, observed=(observations_K, predictions, radii))
                            local["observed_holdout"] = observed_holdout(
                                fixed, split_rows, p["times_s"], [predictions[:2], predictions[2:]],
                                radii, observations_K)
                        if sample_design:
                            local["sample_design"] = indispensable(
                                relaxed, split_rows, p["times_s"], fraction_allowance)
                    result["neighborhood"]["causal"] = local
        if fraction_allowance is not None:
            if "minimum_pulse_radius_K" not in result:
                result["unresolved"] = "no verified pulse optimum at specified split resolution"
            return result
        return dict(result, unresolved="no verified joint optimum")
    key = "minimum_offset_allowance_K" if offset is None else "minimum_fraction_allowance"
    result[key] = _range([solution[-1]])
    return dict(result, **witness(solution, predictions))


def witness(solution, predictions):
    x, y, b, u, v, c, *gains, _ = solution
    values = [[dot(r, solution) for r in m] for m in predictions]
    return dict(offsets_K=list(map(str, [b, c])), gains=list(map(str, gains)),
                solid_bead_rejected=[list(map(str, r)) for r in ((1-x-y, x, y), (1-u-v, u, v))],
                common_K=[str((min(r)+max(r))/2) for r in zip(*values, strict=True)])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("files", nargs=3, help="common calibration and its two pulse files")
    p.add_argument("--offset", nargs="+", type=float, default=[.00005, .0001, .00015])
    p.add_argument("--log-time", action="store_true",
                   help="also bound calibration changes by static energy and relative time")
    p.add_argument("--shared-clock", action="store_true",
                   help="also propagate the follow-up clock radius through calibration")
    p.add_argument("--channels", choices=CHANNELS, nargs="+", default=list(CHANNELS),
                   help="independently observed fraction channels")
    p.add_argument("--channel-scales", type=float, nargs="+",
                   help="positive multipliers of the common split radius in channel order")
    p.add_argument("--observed-change", nargs=2, type=float, action="append",
                   metavar=("TIME_S", "CHANGE_K"), help="held-out pulse change, repeat for each time")
    p.add_argument("--holdout-s", type=float, nargs="+",
                   help="vary only the common reading radius at these pulse times (s)")
    p.add_argument("--sample-design", action="store_true",
                   help="check whether indispensable pulse samples suffice for separation")
    p.add_argument("--spill-rms-W-m2", type=float,
                   help="spatial RMS flux limit at 100 mW relocation")
    p.add_argument("--spill-imbalance-W", type=float,
                   help="maximum absolute power difference between halves at 100 mW relocation")
    p.add_argument("--spill-peak-W-m2", type=float,
                   help="alternative nonnegative patch shapes, peak flux at 100 mW relocation")
    p.add_argument("--shared-spill", type=int,
                   help="tangent divisions for one energy history per model")
    p.add_argument("--spill-window", nargs=3, action="append", type=float,
                   metavar=("START_S", "END_S", "SCALE"),
                   help="allowed relocation interval and relative peak, zero outside all windows")
    p.add_argument("--energy-limit", action="store_true",
                   help="minimum relocated joules for possible overlap of the affine envelopes")
    p.add_argument("--spill-energy-J", type=float,
                   help="upper bound on integrated relocated energy after heater gain (J)")
    p.add_argument("--spill-fraction", type=float, default=0.,
                   help="fraction of direct heater power possibly delivered to the contact patch")
    p.add_argument("--direct-decay", action="store_true",
                   help="use collocated heat step decay in the causal pulse budget")
    p.add_argument("--clock-drift", type=float, default=0.,
                   help="growth of the fractional rate error envelope per second from each start")
    p.add_argument("--clock-rate", type=float, default=0.,
                   help="relative radius for one follow-up clock scaling all nominal ages")
    p.add_argument("--causal", action="store_true", help="also solve with sample-specific costs")
    p.add_argument("--fraction", type=float, help="fix split resolution and minimize pulse radius")
    p.add_argument("--sample", nargs="+", type=float)
    p.add_argument("--reserve", type=float, default=0.)
    p.add_argument("--jump", type=float, default=.01)
    p.add_argument("--jumps", type=float, nargs=2, help="independent jump times (s), overrides --jump")
    p.add_argument("--spread-s", type=float, default=0.,
                   help="half separation of two equally weighted readout lags (s)")
    p.add_argument("--step-K", type=float, default=0., help="reserve per follow-up step")
    for name in ("lag", "off"):
        p.add_argument("--"+name+"-position", type=float, nargs=2, default=[1., -1.],
                       help="signed fractions of the two drift half-widths")
    p.add_argument("--neighborhood", type=float, nargs=5,
                   metavar=("LAG_S", "OFF_S", "JUMP_S", "SAMPLE_S", "STEP_K"),
                   help="allow possible disturbances around a failed nominal fit")
    spread = p.add_mutually_exclusive_group()
    spread.add_argument("--spread-radius-s", type=float,
                        help="half separation uncertainty using the panel energy slope estimate")
    spread.add_argument("--spread-uncertainty", type=float, nargs=2, metavar=("RADIUS_S", "SLOPE_K_S"),
                   help="uncertainty in half separation and unfiltered calibration slope bound")
    p.add_argument("--calibration-step-K", type=float, default=0.,
                   help="possible absolute error of every pure calibration response")
    args = p.parse_args()
    observations = None
    if args.observed_change:
        observations = dict(args.observed_change)
        if len(observations) != len(args.observed_change):
            p.error("duplicate observation time")
    if args.sample is None:
        args.sample = [0.] if args.neighborhood else [0., .0000001, .0000005]
    files = []
    for path in args.files:
        with open(path, encoding="utf8") as stream:
            files.append(json.load(stream))
    if args.spread_radius_s is not None:
        slope = max(max(calibration_slopes(fit["depth_contrast"]).values())
                    for record in files[1:] for fit in record["fits"])
        args.spread_uncertainty = [args.spread_radius_s, slope]
    for e in ([None, *args.offset] if args.fraction is None else args.offset):
        for t in args.sample:
            print(json.dumps(joint(files[0], files[1:], e, reserve=args.reserve, sample_s=t,
                                   channels=args.channels, channel_scales=args.channel_scales,
                                   jump=args.jump, jumps=args.jumps, step_K=args.step_K,
                                   lag_position=args.lag_position, off_position=args.off_position,
                                   neighborhood_radii=args.neighborhood,
                                   calibration_step_K=args.calibration_step_K, spread_s=args.spread_s,
                                   spread_uncertainty=args.spread_uncertainty, fraction_allowance=args.fraction,
                                   causal=args.causal, clock_rate=args.clock_rate,
                                   shared_clock=args.shared_clock, log_time=args.log_time,
                                   clock_drift=args.clock_drift, direct_decay=args.direct_decay,
                                   spill_windows=args.spill_window, shared_spill=args.shared_spill,
                                   spill_energy_J=args.spill_energy_J, energy_limit=args.energy_limit,
                                   spill_fraction=args.spill_fraction, spill_peak_W_m2=args.spill_peak_W_m2,
                                   spill_rms_W_m2=args.spill_rms_W_m2,
                                   spill_imbalance_W=args.spill_imbalance_W, sample_design=args.sample_design,
                                   holdout_s=args.holdout_s, observations_K=observations),
                             allow_nan=False))
