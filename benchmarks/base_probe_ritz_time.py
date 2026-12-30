"""Recompute delayed patch windows with high-precision confluent pole residues."""
import argparse
import json
import math

from mpmath import mp
import numpy as np

from .base_probe_ritz import problem
from .base_probe_ritz_clock import histories, ticks
from .base_sync import _propagate


def ramp(ctx, square, decay, tau, *, step=False, integrated=True):
    """Optionally integrated filtered unit ramp or step, allowing coincident oscillator and lag poles."""
    if square <= 0 or decay < 0 or tau <= 0:
        raise ValueError("require positive square and lag, nonnegative decay")
    disc = decay**2-4*square
    fast = -(decay+ctx.sqrt(disc))/2
    lag = -1/tau
    # Detect exact coincidence before dividing by a numerically split gap.
    if lag**2+decay*lag+square == 0:
        roots = [lag, -decay-lag]
    else:
        roots = [fast, fast if disc == 0 else square/fast]
    poles = [ctx.zero]*(1+int(integrated)+int(not step))+[lag]+roots
    terms = []
    for pole in dict.fromkeys(poles):
        # Remove all copies of this pole, then expand each remaining
        # reciprocal factor as a truncated geometric series around it.
        order = poles.count(pole)
        coeff = [1/tau]+[ctx.zero]*(order-1)
        for other in poles:
            if other == pole:
                continue
            for j in range(order):
                coeff[j] = (coeff[j]-(coeff[j-1] if j else 0))/(pole-other)
        terms.append((pole, [c/math.factorial(j) for j, c in enumerate(reversed(coeff))]))

    def evaluate(t):
        if t <= 0:
            return ctx.zero
        values = []
        for pole, coeff in terms:
            value = coeff[-1]
            for c in reversed(coeff[:-1]):
                value = value*t+c
            values.append(ctx.exp(pole*t)*value)
        return ctx.re(ctx.fsum(values))

    return evaluate


def reference(square, projection, force, times, tau, samples, digits, *, decay=None, instantaneous=False):
    ctx = mp.clone()
    ctx.dps = digits
    knots = list(map(ctx.mpf, times))
    lags = [[ctx.mpf(x)-k for k in knots[:-1]] for x in samples]
    unique = set(t for row in lags for t in row)
    areas = [ctx.zero]*len(samples)
    for j, (lam, weight, f) in enumerate(zip(square, projection, force.T, strict=True)):
        s = ctx.mpf(lam)
        damping = 20+ctx.mpf(".0001")*s if decay is None else ctx.mpf(decay[j])
        response = ramp(ctx, s, damping, ctx.mpf(tau), integrated=not instantaneous)
        if f[0]:
            step = ramp(ctx, s, damping, ctx.mpf(tau), step=True, integrated=not instantaneous)
            for i, row in enumerate(lags):
                areas[i] += ctx.mpf(weight)*ctx.mpf(f[0])*step(row[0])
        values = {t: response(t) for t in unique}
        slopes = [(ctx.mpf(b)-ctx.mpf(a))/(end-start) for a, b, start, end in
                  zip(f[:-1], f[1:], knots[:-1], knots[1:], strict=True)]
        jumps = [b-a for a, b in zip([ctx.zero]+slopes[:-1], slopes, strict=True)]
        for i, row in enumerate(lags):
            areas[i] += ctx.mpf(weight)*ctx.fsum(values[t]*j for t, j in zip(row, jumps, strict=True))
    if instantaneous:
        return areas
    return [(b-a)/(ctx.mpf(end)-ctx.mpf(start)) for a, b, start, end in
            zip(areas[::2], areas[1::2], samples[::2], samples[1::2], strict=True)]


def study(p, offsets=(0., .03707, .07), digits=40, per_ms=100):
    if digits < 20 or per_ms <= 0:
        raise ValueError("at least 20 decimal digits and positive clock density required")
    meta, square, projection, force, times, decay, tau = problem(p, (.07, .09, .05, .07), (0., 0.))
    windows = np.asarray(meta["windows_s"])[None]+np.asarray(offsets)[:, None, None]
    samples = windows.ravel()
    if windows.min() < times[0] or windows.max() > times[-1]:
        raise ValueError("delay exceeds drive")
    exact = reference(square, projection, force, times, tau, samples, digits)
    dt = .001/per_ms
    grid = histories(square, projection, force, times, decay, tau, [len(square)], dt)
    direct = _propagate(square, projection, force, times, samples, decay, tau, False, integrate=True)

    def compare(areas):
        means = np.diff(areas.reshape(windows.shape))/np.diff(windows)
        return [[float(float(x)-y) for x, y in zip(pair, ref, strict=True)] for pair, ref in
                zip(means[..., 0], [exact[i:i+2] for i in range(0, len(exact), 2)], strict=True)]

    return dict(p=p, digits=digits, per_ms=per_ms, offsets_s=list(offsets),
                reference_m=[[str(a), str(b)] for a, b in zip(exact[::2], exact[1::2], strict=True)],
                grid_minus_reference_m=compare(grid[ticks(samples, dt), 0]),
                direct_minus_reference_m=compare(direct))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--degrees", nargs="+", type=int, default=[2, 3])
    parser.add_argument("--digits", type=int, default=40)
    parser.add_argument("--per-ms", type=int, default=100)
    parser.add_argument("--offsets", nargs="+", type=float, default=[0., .03707, .07])
    args = vars(parser.parse_args())
    for p in args.pop("degrees"):
        try:
            result = study(p, **args)
        except (ValueError, ArithmeticError, np.linalg.LinAlgError) as exc:
            result = dict(p=p, unresolved=str(exc))
        print(json.dumps(result, allow_nan=False), flush=True)
