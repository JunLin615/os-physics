"""Candidate loaded windows from sampled, detached quadratic overtravel."""
from fractions import Fraction as Q
from math import fsum, sqrt

from mpmath import mp


def windows(left, middle, right, *, min_fraction=None, sample_runs=None):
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
        offset = len(runs)
        for start, end in zip(cuts, cuts[1:]):
            t = (start+end)/2
            if a+t*(v+t*u) > 0:
                runs.append((start, end))

        if sample_runs is not None:
            sample_runs.append(runs[offset:])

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


def coupled_windows(runs, begin, end, state, subdivisions, tolerance):
    """Bisect observed sign changes together. Equal endpoint masks can miss pairs."""
    import numpy as np

    pieces, events = [], []
    for lo, hi in runs:
        a = begin if lo == 0 else begin+float(lo)*(end-begin)
        b = end if hi == 1 else begin+float(hi)*(end-begin)
        grid = [a]+[a+(b-a)*(i/subdivisions) for i in range(1, subdivisions)]+[b]
        if any(x >= y for x, y in zip(grid, grid[1:])):
            raise ValueError("coupled grid below time resolution")
        cuts = [lo]
        left = state(a)
        for x, y in zip(grid, grid[1:]):
            right = state(y)
            stack = [(x, y, left, right)]
            left = right
            while stack:
                x0, x1, d0, d1 = stack.pop()
                changed = np.flatnonzero((d0 > 0) != (d1 > 0))
                if not changed.size:
                    continue
                mid = x0+(x1-x0)/2
                if not x0 < mid < x1:
                    raise ValueError("coupled crossing below time resolution")
                if x1-x0 > tolerance:
                    dm = state(mid)
                    stack.extend([(mid, x1, dm, d1), (x0, mid, d0, dm)])
                    continue
                for i in changed:
                    events.append(dict(sample=int(i), entering=bool(d1[i] > 0),
                                       bracket_s=[x0, x1], excess_m=[float(d0[i]), float(d1[i])]))
                cuts.append((Q(mid)-Q(begin))/(Q(end)-Q(begin)))
        cuts.append(hi)
        pieces.extend(zip(cuts, cuts[1:]))
    return pieces, events


def compare_events(predicted, events, begin, end):
    """Compare one interior boundary with one observed change of the same sample and direction."""
    from math import inf, nextafter

    def difference(time, candidate, sign):
        exact = Q(time)-Q(candidate)
        value = float(exact)
        return nextafter(value, sign*inf) if sign*(Q(value)-exact) < 0 else value

    by_sample = {}
    for index, event in enumerate(events):
        by_sample.setdefault((event["sample"], event["entering"]), []).append(index)
    rows = []
    for sample, windows_s in enumerate(predicted):
        # A shared endpoint between positive runs may be a tangency.
        edges = [t for pair in windows_s for t in pair]
        for entering in (True, False):
            observed = by_sample.get((sample, entering), [])
            boundaries = [pair[0 if entering else 1] for pair in windows_s]
            interior = [t for t in boundaries if begin < t < end]
            if not observed and not interior:
                continue
            row = dict(sample=sample, entering=entering, detached_s=interior,
                       coupled_event_indices=observed)
            if len(observed) == len(interior) == 1 and edges.count(interior[0]) == 1:
                lo, hi = events[observed[0]]["bracket_s"]
                t = interior[0]
                row.update(shift_s=[difference(lo, t, -1), difference(hi, t, 1)],
                           timing="later" if lo > t else "earlier" if hi < t else "unresolved")
            else:
                row["timing"] = "unmatched"
            rows.append(row)
    return rows
