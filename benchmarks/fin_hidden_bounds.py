"""Enclose small continuous rises before adding an ambient temperature."""
import argparse
import json
import math

from mpmath.ctx_iv import MPIntervalContext


def enclose(index, cells=512):
    """Exact-decimal version of the synthetic 7.8 mm pulse, split in diffusion age."""
    if index not in (1, 3) or type(cells) is not int or cells < 1 or cells % 4:
        raise ValueError("choose early or late and a positive multiple of four")
    ctx = MPIntervalContext()
    ctx.dps = 45
    h, lag, end = map(ctx.mpf, (".05", ".02", ".2"))
    d, alpha, loss = map(ctx.mpf, (".0078", ".000004", ".04"))
    zero = ctx.mpf(0)
    # K increases across the entire exposure.
    if not d*d/(4*alpha) > loss*end**2+3*end/2:
        raise ArithmeticError("kernel peak inside the integration domain")
    def kernel(i):
        if i == 0:
            return zero
        t = end*i/cells
        return d*ctx.exp(-d*d/(4*alpha*t)-loss*t)/ctx.sqrt(4*ctx.pi*alpha*t**3)

    def ramp(i):
        if i <= 0:
            return zero, zero
        t = end*i/cells
        r = t+lag*(ctx.exp(-t/lag)-1)
        return r, (t*t/2-lag*r)/end

    def pulse(i):
        j = cells-i-(index-1)*(cells//4)
        r, s, t = ramp(j), ramp(j-cells//4), ramp(j-cells//2)
        return tuple((x-2*y+z)/h for x, y, z in zip(r, s, t))

    level, mean = zero, zero
    k, (p, q) = kernel(0), pulse(0)
    for i in range(1, cells+1-(index-1)*(cells//4)):
        new, (v, w) = kernel(i), pulse(i)
        # The filtered triangle is unimodal. Its slope changes sign when
        # input minus indication changes sign on the descending ramp.
        mass = ctx.mpf([k.a, new.b])*end/cells
        low = min(p.a, v.a)
        if low < 0:
            low = zero
        # The derivative at each end has the sign of input minus output.
        # Use unity as upper bound whenever the peak cannot be excluded.
        def diff(j, value):
            u = abs(cells-j-index*(cells//4))
            return max(0, cells//4-u)*ctx.mpf(4)/cells-value
        high = max(p.b, v.b) if diff(i, v).b < 0 or diff(i-1, p).a > 0 else ctx.mpf(1)
        level += mass*ctx.mpf([low, high])
        mean += mass*ctx.mpf([max(zero, w.a), q.b])
        k, p, q = new, v, w

    L = ctx.mpf(".02")
    tail = zero
    for x in (2*L-d, 2*L+d):
        tail += ctx.exp(-x*x/(4*alpha*end))/(1-ctx.exp(-L*(x+L)/(alpha*end)))
    error = ctx.mpf([-tail.b, tail.b])
    return level+error, mean+error


def bounds(x):
    return [math.nextafter(float(x.a), -math.inf), math.nextafter(float(x.b), math.inf)]


def study(cells=512):
    gains = [enclose(i, cells) for i in (1, 3)]
    result = dict(cells=cells, unit=[dict(end_K=bounds(e), mean_K=bounds(m)) for e, m in gains])
    if not all(e.a > 0 for e, m in gains):
        return dict(result, unresolved="endpoint not separated from zero")
    ratios = [bounds(m/e) for e, m in gains]
    return dict(result, mean_per_end=ratios, separated=ratios[0][0] > ratios[1][1])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cells", type=int, default=512)
    print(json.dumps(study(**vars(p.parse_args())), allow_nan=False))
