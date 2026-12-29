"""Recompute signed shutter totals from binary64 inputs at higher precision."""
from bisect import bisect_right

from mpmath import mp


def totals(channels, epoch):
    ctx = mp.clone()
    ctx.dps = 70
    real = lambda x: ctx.mpf(float(x))
    terms, traces = [], []
    grid = {ctx.zero, ctx.one}
    for sign, times, freq, knots, a, b in channels:
        start, stop = map(real, (knots[0], knots[-1]))
        width = stop-start
        origin = start-real(epoch)
        axis = [(real(t)-start)/width for t in times]
        grid.update(x for x in axis if 0 < x < 1)
        tones = []
        for f, cosine, sine in zip(freq, a, b):
            cycles = real(f)*width
            amp = sign*ctx.mpc(real(cosine), -real(sine))
            amp *= ctx.expjpi(2*real(f)*origin)
            tones.append((cycles, amp))
            terms.append((cycles, amp*ctx.expjpi(cycles)))

        values = [ctx.fsum((amp*ctx.expjpi(2*f*x)).real for f, amp in tones)
                  for x in axis]
        traces.append((axis, values))

    def gain(x):
        return ctx.sinpi(x)/(ctx.pi*x) if x else ctx.one

    dc = ctx.fsum(a.real for f, a in terms if not f)
    grouped = {}
    for f, a in terms:
        if f:
            grouped.setdefault(f, []).append(a)
    terms = [(f, ctx.fsum(group)) for f, group in grouped.items()]
    level = ctx.fsum(a.real*gain(f) for f, a in terms)
    second = ctx.fsum(((a*b).real*gain(f+g)+(a*b.conjugate()).real*gain(f-g))/2
                      for f, a in terms for g, b in terms)
    power = second-level**2
    level += dc
    if power < 0:
        raise ArithmeticError("unresolved continuous power at 70 digits")

    def interpolate(axis, values, x):
        i = min(len(axis)-2, bisect_right(axis, x)-1)
        return values[i]+(values[i+1]-values[i])*(x-axis[i])/(axis[i+1]-axis[i])

    x = sorted(grid)
    y = [ctx.fsum(interpolate(t, v, u) for t, v in traces) for u in x]
    pieces = [(r-l, (p+q)/2, q-p) for l, r, p, q in zip(x, x[1:], y, y[1:])]
    mean = ctx.fsum(h*m for h, m, _ in pieces)
    variance = ctx.fsum(h*((m-mean)**2+d*d/12) for h, m, d in pieces)
    return [(float(l), float(v)) for l, v in
            [(level, power), (mean, variance), (mean-level, variance-power)]]
