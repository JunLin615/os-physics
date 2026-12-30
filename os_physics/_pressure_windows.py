"""Candidate loaded windows from sampled, detached quadratic overtravel."""
from fractions import Fraction as Q
from math import fsum, sqrt

from mpmath import mp


def windows(left, middle, right, *, min_fraction=None):
    """Union positive portions of fitted quadratics, merging touching runs."""
    ctx = mp.clone()
    ctx.dps = 50
    runs = []
    for values in zip(left, middle, right):
        a, b, c = [Q(float(x)) for x in values]
        u = 2*((a-b)+(c-b))
        v = c-a-u
        cuts = [Q(0), Q(1)]
        if not u:
            if v:
                cuts.append(-a/v)
        else:
            disc = v*v-4*u*a
            if disc > 0:
                # Solve for the larger-magnitude root without cancellation.
                def real(x):
                    return ctx.mpf(x.numerator)/x.denominator
                root = ctx.sqrt(real(disc))
                q = -(real(v)+(root if v >= 0 else -root))/2
                for x in (q/real(u), real(a)/q):
                    if 0 < x < 1:
                        t = Q(float(x))
                        if t in cuts:
                            raise ValueError("distinct pressure roots below time resolution")
                        cuts.append(t)
            elif disc == 0:
                cuts.append(-v/(2*u))
        cuts = sorted(set(x for x in cuts if 0 <= x <= 1))
        for start, end in zip(cuts, cuts[1:]):
            t = (start+end)/2
            if a+t*(v+t*u) > 0:
                runs.append((start, end))

    union = []
    for start, end in sorted(runs):
        if union and start <= union[-1][1]:
            union[-1][1] = max(end, union[-1][1])
        else:
            union.append([start, end])
    if min_fraction is None:
        return union
    # Split the union at separated individual entries and exits. Always
    # keep both outer endpoints, even for very short isolated windows.
    split = []
    endpoints = iter(sorted({t for pair in runs for t in pair}))
    t = next(endpoints, None)
    for start, end in union:
        last = start
        while t is not None and t <= end:
            if t-last >= min_fraction and end-t >= min_fraction:
                split.append([last, t])
                last = t
            t = next(endpoints, None)
        split.append([last, end])
    return split


def integrate(runs, begin, end, evaluate, panels):
    """Composite open two-point Gauss on candidate loaded windows."""
    rows = []
    for lo, hi in runs:
        a = begin if lo == 0 else begin+float(lo)*(end-begin)
        b = end if hi == 1 else begin+float(hi)*(end-begin)
        dt = (b-a)/panels
        forces = []
        for j in range(panels):
            for sign in (-1, 1):
                time = a+dt*(j+.5+sign/sqrt(12))
                if not a < time < b or (forces and time <= forces[-1][0]):
                    raise ValueError("pressure window below time resolution")
                forces.append((time, evaluate(time)))
        rows.append(dict(window_s=[a, b], samples_s_N=[list(pair) for pair in forces],
                         gauss_N_s=dt/2*fsum(force for _, force in forces)))
    return rows
