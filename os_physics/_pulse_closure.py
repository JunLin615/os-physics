"""Resolve normal changes inside a projected overlap on a trial path."""
from collections import deque

import numpy as np
from numpy.polynomial import chebyshev as cheb

from ._pulse_area import _pieces, TRIANGLE_RULE
from .surface_contact import _interfaces


def normals(structure, patches):
    ids, _, direction, *_ = _interfaces(np.asarray(structure["nodes_m"]),
                                        structure["tetrahedra"], patches, True, structure["frame"])
    return [direction[np.flatnonzero(ids == i)[0]] for i in range(len(patches))]


def _bound(control, normal, offset):
    """Enclose every convex pair gap on a local quadratic Bézier arc."""
    # Each edge is a convex sum of its three controls. The cross product
    # therefore lies in the hull of all nine control edge cross products.
    tri = control.reshape(3,2,3,3)
    edges = tri[:,:,1:] - tri[:,:,:1]
    raw = np.cross(edges[:,None,:,0], edges[None,:,:,1]).reshape(9,2,3)
    centre = raw.mean(axis=0)
    lengths = np.linalg.norm(centre, axis=-1)
    radius = np.linalg.norm(raw-centre, axis=-1).max(axis=0)
    projection = centre @ normal
    if np.any(abs(projection) <= radius):
        return None
    # Normalization changes a vector by at most 2*radius/|centre|
    # relative to the normalized centre. Apply again to the bisector.
    units = centre * (np.sign(projection)/lengths)[:,None]
    total = units.sum(axis=0)
    size = np.linalg.norm(total)
    if not size:
        return None
    error = min(2., 4.*np.sum(radius/lengths)/size)
    delta = (tri[:,0,:,None] - tri[:,1,None,:]).reshape(-1,3)
    margin = error * np.linalg.norm(delta, axis=1)
    gap = delta @ (total/size) + offset
    return float((gap-margin).min()), float((gap+margin).max())


def _arc(path, a, b):
    # Restrict to [a,b] by evaluating the symmetric quadratic blossom.
    start, control, end = path

    def point(u,v):
        return ((1-u)*(1-v)*start + (u*(1-v)+v*(1-u))*control + u*v*end)

    return np.array([point(a,a), point(a,b), point(b,b)])


def probe(path, normal, offset, window, resolution, topology=()):
    """Find loaded/unloaded witnesses on the same clipped rule as Area.map."""
    start, control, end = path
    patch = dict(faces=[[0,1,2]], other=[[3,4,5]])

    def gaps(u):
        x = (1-u)**2*start + 2*u*(1-u)*control + u**2*end
        values = []
        for _, _, _, n, _, left, right in _pieces(x, [patch], [normal]):
            gap = TRIANGLE_RULE @ (left @ x[:3] - right @ x[3:]) @ n + offset
            values.extend(gap)
        return np.asarray(values)

    cache = {}

    def regime(u):
        if u not in cache:
            cache[u] = gaps(u)
        values = cache[u]
        return 0 if not np.any(values < 0) else (1 if np.any(values >= 0) else 2)

    def loaded(u):
        return regime(u) > 0

    lo, hi = window
    samples = np.linspace(lo, hi, 17).tolist()
    if topology:
        cuts = [lo,*topology,hi]
        samples = sorted(set(samples+list(topology)+[(a+b)/2 for a,b in zip(cuts,cuts[1:])]))
    # The all-vertex bound can stay mixed even where all quadrature
    # points are compressed. Look for local extrema of each point gap
    # on each fixed-topology arc. Only real clipped evaluations count
    # as witnesses. The polynomial is never used to exclude a switch.
    predictors = []
    nodes = cheb.chebpts1(9)
    cuts = [lo, *topology, hi]
    for a,b in zip(cuts, cuts[1:]):
        if b-a <= resolution:
            continue
        envelope = _bound(_arc(path,a,b), normal, offset)
        if envelope is not None and (envelope[0] >= 0 or envelope[1] < 0):
            continue
        grid = (a+(nodes+1)*(.5*(b-a))).tolist()
        for u in grid:
            regime(u)
        traces = [cache[u] for u in grid]
        if len({len(row) for row in traces}) != 1 or not traces[0].size:
            continue
        for coeff in cheb.chebfit(nodes, traces, 8).T:
            scale = max(abs(coeff))
            if scale == 0:
                continue
            derivative = cheb.chebder(cheb.chebtrim(coeff/scale, 1e-12))
            for z in cheb.chebroots(derivative):
                if abs(z.imag) < 1e-10 and -1 < z.real < 1:
                    predictors.append(float(a+(z.real+1)*(.5*(b-a))))
    samples = sorted(set(samples).union(cache, predictors))
    phases = {u: regime(u) for u in samples}
    states = {u: value>0 for u,value in phases.items()}
    todo = deque(zip(samples, samples[1:]))
    unresolved, compressed = [], []
    # Breadth first so a mixed contact region cannot spend the whole
    # geometry budget at one end of the interval.
    while todo:
        a,b = todo.popleft()
        if a == b:
            continue
        bounds = _bound(_arc(path,a,b), normal, offset)
        if bounds is not None:
            lower, upper = bounds
            if lower >= 0 and not states[a] and not states[b]:
                continue
            if upper < 0 and states[a] and states[b]:
                compressed.append([a,b])
                continue  # conditional on the computed overlap window
        mid = (a+b)/2
        if b-a <= resolution or len(states) >= 257 or not a < mid < b:
            unresolved.append([a,b])
            continue
        phases[mid] = regime(mid)
        states[mid] = phases[mid]>0
        todo.extend(((a,mid),(mid,b)))

    samples = sorted(states)
    values = [states[u] for u in samples]
    switches = []
    for a, b, before, after in zip(samples, samples[1:], values, values[1:]):
        if before == after:
            continue
        while b-a > resolution:
            mid = (a+b)/2
            if not a < mid < b:
                raise ValueError("normal sweep time unresolved")
            if loaded(mid) == before:
                a = mid
            else:
                b = mid
        switches.append(dict(bracket=[a,b], loaded=after))
    # A fully compressed patch can unload locally without ever losing
    # its resultant. Track this second threshold independently.
    partial = []
    for a,b in zip(samples,samples[1:]):
        full = phases[a]==2
        if full == (phases[b]==2) or 1 not in (phases[a],phases[b]):
            continue
        while b-a > resolution:
            mid = (a+b)/2
            if not a < mid < b:
                raise ValueError("partial closure time unresolved")
            if (regime(mid)==2) == full:
                a = mid
            else:
                b = mid
        partial.append(dict(bracket=[a,b], fully_loaded=not full))
    return dict(partial_switches=partial, first_mixed=phases[lo]==1, first_loaded=values[0], samples=len(samples),
                max_unsampled_fraction=max((b-a for a,b in zip(samples,samples[1:])), default=0.),
                compressed_windows=sorted(compressed),
                uncertain_windows=sorted(unresolved), switches=switches)


def restrict(candidates, patches, directions, start, end, step, resolution):
    control = end-.5*step
    limit = 1.
    for row in candidates:
        i,j,k = row["pair"]
        law = patches[i]
        ids = [*law["faces"][j], *law["other"][k]]
        path = [x[ids] for x in (start, control, end)]
        offset = law.get("gap_m", 0.) - law.get("preload_Pa", 0.)/law["kn_Pa_m"]
        row["closure"] = report = probe(path, directions[i], offset, row["window"], resolution,
                                        row.get("topology", ()))
        partial = report["partial_switches"]
        if len(partial)>=2:
            witness = (partial[0]["bracket"][1]+partial[1]["bracket"][0])/2
            if witness > resolution:
                limit = min(limit,witness)
        changes = report["switches"]
        if len(changes) >= 2:
            # Witness a hidden excursion, then re-solve the shorter step.
            a, b = changes[0]["bracket"][1], changes[1]["bracket"][0]
            if (a+b)/2 > resolution:
                limit = min(limit, (a+b)/2)
    return limit

def _union(windows):
    merged = []
    for a,b in sorted(windows):
        if merged and a <= merged[-1][1]:
            merged[-1][1] = max(b, merged[-1][1])
        else:
            merged.append([a,b])
    return merged


def coverage(candidates, duration):
    """Union across pairs on the same accepted quadratic step, in local seconds."""
    from math import fsum

    def collect(key):
        return _union([[duration*a,duration*b] for row in candidates for a,b in row["closure"][key]])

    def length(windows):
        return fsum(b-a for a,b in windows)

    known = collect("compressed_windows")
    uncertain = collect("uncertain_windows")
    possible = _union(known+uncertain)
    return dict(compressed_windows_s=known, uncertain_windows_s=uncertain,
                any_loaded_s=[length(known),length(possible)],
                unresolved_pair_s=length(uncertain))
