"""Paired calorimeters that change integrating period at specified readings."""
import argparse
import json

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

from .tank_timing import _validate
from .tank_windows import _epochs, scenarios


def _fit(data, delays, menu, segment, epoch, pause, skew, bias, radius, jump, discrete, panels=1):
    """Continuous period relaxation or exact finite-menu model."""
    n = len(epoch)
    count, zones = segment[-1]+1, epoch[-1]+1
    # Per meter: initial offset, periods, zeros, zero energies, positive
    # endpoint shifts and signs, then optional segment menu selectors.
    partition = not discrete and panels > 1 and menu[0] < menu[-1] and bias > 0
    options = len(menu) if discrete else panels if partition else 0
    breaks = np.linspace(menu[0], menu[-1], panels+1) if partition else None
    size = 1+count+zones+5*n+count*options
    basis = np.eye(2*size+1)
    peak = basis[-1]
    lower = np.full(len(basis), -np.inf)
    upper = -lower
    integer = np.zeros(len(basis))
    rows, lo, hi = [], [], []

    def constrain(expr, left, right):
        rows.append(expr)
        lo.append(left)
        hi.append(right)

    def binary(unit):
        idx = np.argmax(unit)
        lower[idx], upper[idx], integer[idx] = 0, 1, 1

    clocks = []
    for i, (key, values) in enumerate(data.items()):
        block = basis[i*size:(i+1)*size]
        initial = block[0]
        periods, zeros, energy, positive, signs, choices = np.split(
            block[1:], count+np.array([0, zones, zones+n, zones+3*n, zones+5*n]))
        for j, width in enumerate(periods):
            constrain(width, menu[0], menu[-1])
            constrain(width-peak, -np.inf, 1)
            constrain(width+peak, 1, np.inf)
            if options:
                selected = choices.reshape(count, options, len(basis))[j]
                for unit in selected:
                    binary(unit)
                constrain(selected.sum(axis=0), 1, 1)
                if discrete:
                    constrain(width-menu@selected, 0, 0)
                else:
                    constrain(width-breaks[:-1]@selected, 0, np.inf)
                    constrain(width-breaks[1:]@selected, -np.inf, 0)
        for zero in zeros:
            constrain(zero, -bias, bias)
        for delta in np.diff(zeros, axis=0):
            constrain(delta, -jump, jump)

        power = np.r_[0., values, 0.]
        delay = delays[key]
        clock = []
        start = initial
        for k in range(n):
            w, z, e = periods[segment[k]], zeros[epoch[k]], energy[k]
            # Convex envelope of e = w*z over the width and zero box.
            for edge, direction in ((menu[0], 1), (menu[-1], -1)):
                constrain(e-edge*z+direction*bias*w, direction*bias*edge, np.inf)
                constrain(e-edge*z-direction*bias*w, -np.inf, -direction*bias*edge)
            if discrete:
                for width, flag in zip(menu, choices.reshape(count, len(menu), len(basis))[segment[k]]):
                    slack = bias*max(width-menu[0], menu[-1]-width)
                    constrain(e-width*z+slack*flag, -np.inf, slack)
                    constrain(e-width*z-slack*flag, -slack, np.inf)

            elif partition:
                flags = choices.reshape(count, options, len(basis))[segment[k]]
                # On [l,h] the exact product obeys |e-l*z| <= bias*(w-l)
                # and |e-h*z| <= bias*(h-w). Outside an inactive interval
                # the violation is at most twice bias times its distance.
                for l, h, flag in zip(breaks, breaks[1:], flags):
                    for edge, direction, distance in ((l, 1, l-menu[0]), (h, -1, menu[-1]-h)):
                        slack = 2*bias*distance
                        for sign in (-1, 1):
                            expr = sign*(e-edge*z)-direction*bias*w+slack*flag
                            constrain(expr, -np.inf, slack-direction*bias*edge)

            # Endpoint error = linear expression minus (tick - accumulated pause).
            integral = np.zeros(len(basis))
            constant = values[k]
            for side, expr in enumerate((start, start+w)):
                idx = 2*k+side
                tick = k+side
                offset = tick-pause[k]
                constrain(expr, offset-delay, offset+delay)
                clock.append(expr)
                left, right = power[tick:tick+2]
                sign = 2*side-1
                integral += sign*left*expr
                constant -= sign*left*offset
                if left != right:
                    # Positive part p = max(error, 0); h marks a late endpoint.
                    p, h = positive[idx], signs[idx]
                    binary(h)
                    constrain(p, 0, delay)
                    constrain(p-delay*h, -np.inf, 0)
                    constrain(p-expr, -offset, np.inf)
                    constrain(p-expr+delay*h, -np.inf, delay-offset)
                    integral += sign*(right-left)*p
            constrain(integral+e-radius*w, -np.inf, -constant)
            constrain(integral+e+radius*w, -constant, np.inf)
            start = start+w
        clocks.append(np.array(clock))
    for difference in clocks[0]-clocks[1]:
        constrain(difference, -skew, skew)
    fit = milp(peak, integrality=integer, bounds=Bounds(lower, upper),
               constraints=LinearConstraint(rows, lo, hi), options={"mip_rel_gap": 0.})
    if fit.status == 2:
        return None
    if not fit.success:
        raise RuntimeError(fit.message)
    value = fit.fun if discrete or not integer.any() else fit.mip_dual_bound
    return value, np.split(fit.x[:-1], 2)


def minimum(histories, delays_s, widths_s, *, cuts=(), resets=(), reset_s=0.,
            skew_s=.66, bias_W=.1, radius_W=.08, jump_W=.01, panels=1):
    """Solve the menu and bracket continuous period error with checked schedules."""
    if type(panels) is not int or panels < 1:
        raise ValueError("positive integer panel count required")
    if len(histories) != 2 or histories.keys() != delays_s.keys():
        raise ValueError("need two matching histories and delay bounds")
    if not all(0 <= x < np.inf for x in (reset_s, skew_s, jump_W)):
        raise ValueError("invalid timing or jump bounds")
    n = np.size(next(iter(histories.values())))
    for key, values in histories.items():
        _validate(delays_s[key], bias_W, radius_W, 0.)
        if not n or np.shape(values) != (n,) or not np.isfinite(values).all():
            raise ValueError("need matching nonempty finite histories")
    if np.ndim(widths_s) != 1 or not len(widths_s):
        raise ValueError("need a nonempty vector of periods")
    menu = np.unique(np.asarray(widths_s, float))
    if not np.isfinite(menu).all() or menu[0] <= 0:
        raise ValueError("need positive finite periods")
    segment, epoch = _epochs(cuts, n), _epochs(resets, n)
    pause = epoch*reset_s
    args = (histories, delays_s, menu, segment, epoch, pause, skew_s, bias_W, radius_W, jump_W)
    relaxed = _fit(*args, False, panels)
    if relaxed is None:
        return dict(continuous_excluded=True, menu_excluded=True)
    result = dict(continuous_lower_ppm=float(relaxed[0]*1e6))
    # Try the actual interior periods of the relaxation. Release the
    # starts, period assignments and zeros, and enforce e=w*z exactly
    # on this new menu. A failed search says nothing about other periods.
    periods = np.concatenate([b[1:segment[-1]+2] for b in relaxed[1]])
    # Deduplicate at the picosecond scale for this search only.
    offered = np.unique(np.clip(np.r_[1., np.round(periods, 12)], menu[0], menu[-1]))
    result["candidate_periods_s"] = offered.tolist()
    best = np.inf
    for candidate, original in ((offered, False), (menu, True)):
        try:
            trial = (*args[:2], candidate, *args[3:])
            fit = _fit(*trial, True)
            if fit is None:
                result["menu_excluded" if original else "candidate_excluded"] = True
                continue
            witness = _verify(fit, relaxed[0], *trial)
        except RuntimeError as exc:
            result["menu_unresolved" if original else "candidate_unresolved"] = str(exc)
            continue
        if original:
            result.update(minimum_menu_ppm=float(fit[0]*1e6), witness=witness)
        peak = max(abs(w-1) for row in witness.values() for w in row["widths_s"])
        if peak < best:
            best = peak
            result.update(continuous_upper_ppm=peak*1e6, continuous_witness=witness,
                          source="menu" if original else "relaxation_periods")
    if "continuous_witness" not in result:
        result["continuous_unresolved"] = True
    return result


def _verify(fit, lower, histories, delays_s, menu, segment, epoch, pause,
            skew_s, bias_W, radius_W, jump_W):
    peak, blocks = fit
    n = len(epoch)
    witness, clocks = {}, []
    ticks = np.arange(n)
    tol = 1e-8
    for (key, values), block in zip(histories.items(), blocks):
        periods = block[1:segment[-1]+2]
        widths = menu[np.argmin(abs(periods[:, None]-menu), axis=1)][segment]
        zeros = block[len(periods)+1:len(periods)+epoch[-1]+2]
        starts = block[0]+np.r_[0, np.cumsum(widths[:-1])]+pause
        ends = starts+widths
        overlap = np.maximum(0., np.minimum(ends[:, None], ticks+1)
                             - np.maximum(starts[:, None], ticks))
        means = overlap@values/widths
        clocks.append(np.r_[starts-ticks, ends-ticks-1])
        if (peak < lower-tol or abs(widths-1).max() > peak+tol
                or abs(clocks[-1]).max() > delays_s[key]+tol
                or abs(zeros).max() > bias_W+tol or np.any(abs(np.diff(zeros)) > jump_W+tol)
                or abs(means+zeros[epoch]).max() > radius_W+tol):
            raise RuntimeError("failed independent window overlap or clock verification")
        witness[key] = dict(widths_s=widths.tolist(), starts_s=starts.tolist(),
                            zeros_W=zeros.tolist(), averages_W=means.tolist())
    if abs(clocks[0]-clocks[1]).max() > skew_s+tol:
        raise RuntimeError("failed endpoint skew verification")
    return witness


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--indices", type=int, nargs="+", default=[0])
    parser.add_argument("--cuts", type=int, nargs="*", default=[1, 5, 6])
    parser.add_argument("--widths-s", type=float, nargs="+", default=[.8, .9, 1., 1.1, 1.2])
    parser.add_argument("--panels", type=int, default=1)
    args = parser.parse_args()
    _, _, records = scenarios(2, indices=args.indices)
    settings = dict(delays_s=dict(total=.8, wall=.15), resets=[1, 5, 6], reset_s=.001,
                    cuts=args.cuts, widths_s=args.widths_s, panels=args.panels)
    rows = []
    for index, record in zip(args.indices, records):
        try:
            row = minimum({k: record[k+"_delta_W"] for k in settings["delays_s"]}, **settings)
        except RuntimeError as exc:
            row = dict(unresolved=str(exc))
        rows.append(dict(index=index, **row))
    print(json.dumps(dict(**settings, rows=rows), allow_nan=False))
