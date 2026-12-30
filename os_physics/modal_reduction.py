"""Compare truncations under a common physical loading and exposure model."""
from fractions import Fraction as Q
from math import isqrt

import numpy as np

from .modal_gate_box import _bounds, _exact, clock_averages
from .modal_pencil import _certificate, _cut, _estimate, _prepare


def scan(mass, stiffness, square, modes, counts, times, loads, readout,
         force, projection, decay, windows, tau=None, *, mass_per_s, stiffness_s,
         offset_s=(0, 0), rate=(1, 1), contrasts=None, bits=160, affine=False):
    """Enclose full minus retained gate means for each specified count.

    Use full modal arrays and reference data as in modal_pencil.tail_error
    with count=0. Use the same windows, affine clock, lag and optional
    signed contrasts as modal_gate_box.clock_averages. Shared initial
    sensor indications cancel. Each resolved cut reports a list of rows
    even for a single readout. No monotonicity in count is assumed.
    A tuple of strictly increasing boundaries alternates retained and
    omitted bands starting with retained, e.g. (2,4,5) keeps modes
    1,2,5. Every boundary must separate spectral clusters.
    With affine=True return affine_m rows in the normalized coordinates
    of clock_averages in place of intervals_m.
    """
    return scan_histories(mass, stiffness, square, modes, counts, times, [loads], readout,
                          [force], projection, decay, windows, tau, mass_per_s=mass_per_s,
                          stiffness_s=stiffness_s, offset_s=offset_s, rate=rate,
                          contrasts=contrasts, bits=bits, affine=affine)[0]


def scan_histories(mass, stiffness, square, modes, counts, times, loads, readout,
                   force, projection, decay, windows, tau=None, *, mass_per_s, stiffness_s,
                   offset_s=(0, 0), rate=(1, 1), contrasts=None, bits=160, affine=False):
    """Return one scan per history, sharing the complete pencil certificate.

    Stack physical loads and frozen modal forces along a new leading
    history axis. The same sensors, times, clock and modal basis apply
    to all histories. Each retains its own forcing and readout errors.
    """
    return next(scan_clock_cells(
        mass, stiffness, square, modes, counts, times, loads, readout, force, projection,
        decay, windows, tau, mass_per_s=mass_per_s, stiffness_s=stiffness_s,
        offset_s=offset_s, rate=rate, contrasts=contrasts, bits=bits, affine=affine,
        divisions=(1, 1)))["reports"]


def _partition(pair, count):
    if type(count) is not int or count <= 0:
        raise ValueError("positive integer clock divisions required")
    a, b = map(_exact, pair)
    if b < a:
        raise ValueError("ordered clock endpoints required")
    step = (b-a)/count
    for i in range(count):
        yield a+i*step, a+(i+1)*step


def scan_clock_cells(mass, stiffness, square, modes, counts, times, loads, readout,
                     force, projection, decay, windows, tau=None, *, mass_per_s, stiffness_s,
                     offset_s, rate, divisions, contrasts=None, bits=160, affine=True):
    """Yield common clock subrectangles and scan_histories reports.

    divisions=(offset_count, rate_count) gives uniform splits. Each
    affine row uses coordinates local to the returned offset_s and rate
    pairs. Combine drives within a cell before taking extrema over all
    cells. The complete pencil and mechanical estimates are reused.
    """
    no, nr = divisions
    windows = [tuple(pair) for pair in windows]
    offset_s, rate = tuple(offset_s), tuple(rate)
    boundaries, square, patterns, histories = _setup(
        mass, stiffness, square, modes, counts, times, loads, readout, force,
        projection, decay, mass_per_s, stiffness_s)
    for offset in _partition(offset_s, no):
        for scale in _partition(rate, nr):
            reports = [_history(boundaries, square, patterns, inputs, windows, tau,
                                offset, scale, contrasts, bits, affine, cache)
                       for inputs, cache in histories]
            yield dict(offset_s=offset, rate=scale, reports=reports)


def _setup(mass, stiffness, square, modes, counts, times, loads, readout, force,
           projection, decay, mass_per_s, stiffness_s):
    loads, force = list(loads), list(force)
    if not loads or len(loads) != len(force):
        raise ValueError("provide matched nonempty load and force histories")
    times = list(times)
    square = list(map(_exact, square))
    n = len(square)
    counts = list(counts)
    patterns = {}
    for key in counts:
        edges = key if type(key) is tuple else (key,)
        if (not edges or any(type(c) is not int or not 0 < c < n for c in edges)
                or any(a >= b for a, b in zip(edges, edges[1:]))):
            raise ValueError("supply increasing positive boundaries below the spectrum size")
        patterns[key] = edges
    if not counts or len(patterns) != len(counts):
        raise ValueError("supply distinct nonempty truncation choices")
    bounds, gram, energy = _certificate(mass, stiffness, square, modes, 0)
    # Compute each boundary once, even for overlapping band choices
    # or multiple histories. Keep failures local to affected choices.
    boundaries = {}
    for c in sorted({c for edges in patterns.values() for c in edges}):
        try:
            boundaries[c] = _cut(bounds, square, c, gram, energy)
        except ArithmeticError as exc:
            boundaries[c] = str(exc)
    histories = []
    for load, frozen in zip(loads, force, strict=True):
        inputs = _prepare(modes, times, load, readout, frozen, projection, decay,
                          n, n, mass_per_s, stiffness_s)
        histories.append((inputs, {}))
    return boundaries, square, patterns, histories


def _history_rows(boundaries, square, patterns, inputs, cache):
    n = len(square)
    times, load, reads, f, projections, d, alpha, beta, _ = inputs
    reports, rows, cuts = {}, [], {}
    for key, edges in patterns.items():
        bounds_at = [boundaries[c] for c in edges]
        failure = next((b for b in bounds_at if isinstance(b, str)), None)
        if failure is not None:
            reports[key] = dict(unresolved=failure)
            continue
        # Alternate suffixes. Physical errors add by the triangle
        # inequality, but frozen signal cancellation is preserved.
        errors = [Q()]*len(reads)
        weights = projections.copy()
        for c, cut in zip(edges, bounds_at, strict=True):
            if c not in cache:
                cache[c] = _estimate(cut, square, c, times, load, reads, f[:, c:],
                                     projections[:, c:], d[c:], alpha, beta)
            errors = [a+b["readout_error_m"] for a, b in zip(errors, cache[c], strict=True)]
        stops = edges[::2] if len(edges) % 2 else edges[::2]+(n,)
        for a, b in zip((0,)+edges[1::2], stops, strict=True):
            weights[:, a:b] = Q()
        cuts[key] = min(b["cut_gap_lower_s2"] for b in bounds_at), errors
        rows.extend(weights)
    return reports, rows, cuts


def _history(boundaries, square, patterns, inputs, windows, tau, offset_s, rate,
             contrasts, bits, affine, cache):
    times, _, _, f, _, d, *_ = inputs
    reports, rows, cuts = _history_rows(boundaries, square, patterns, inputs, cache)
    if not rows:
        return reports
    boxes = iter(clock_averages(square, d, rows, times, f, windows, tau,
                                offset_s=offset_s, rate=rate, contrasts=contrasts, bits=bits, affine=affine))
    for c, (gap, errors) in cuts.items():
        intervals = []
        for error in errors:
            box = next(boxes)
            if contrasts is None:
                radii = [error]*len(box)
            else:
                radii = [error*sum(abs(_exact(w)) for w in row) for row in contrasts]
            if affine:
                intervals.append([(a, u, v, e+r)
                                  for (a, u, v, e), r in zip(box, radii, strict=True)])
            else:
                intervals.append([(a-r, b+r) for (a, b), r in zip(box, radii, strict=True)])
        reports[c] = dict(cut_gap_lower_s2=gap, readout_error_m=errors)
        reports[c]["affine_m" if affine else "intervals_m"] = intervals
    return {c: reports[c] for c in patterns}


def scan_waveforms(mass, stiffness, square, modes, counts, times, loads, readout,
                   force, projection, decay, tau=None, *, mass_per_s, stiffness_s,
                   subdivisions, bits=160, local=False, knots_s=(),
                   interpolation_target_m=None, max_split=64, restart=False):
    """Enclose full minus retained response throughout the physical drive.

    Use the stacked histories and modal inputs of scan_histories. Split
    every affine load interval into subdivisions equal pieces. Shared
    sensor memory cancels. For each resolved cut, waveforms has one
    report per readout. Interpolate both endpoints of samples_m linearly
    in times_s and widen by the piece's interpolation_m on either side.
    peak_abs_m encloses the supremum of the absolute error over all
    pieces. Its lower bound is witnessed at witness_s. Set local=True
    to also use piecewise velocity estimates for lagged readouts.

    Insert knots_s into the initial grid. For interpolation_target_m
    refine each initial piece once according to the worst curvature
    across resolved traces, with at most max_split children. Inspect
    interpolation_m for capped pieces still exceeding the target. The
    target excludes mechanical and endpoint propagation errors.
    With restart=True, propagate a parallel state on the original
    grid and start each refined parent from this state. This limits
    accumulation of endpoint wrapping across parents. It need not
    reduce every individual radius.
    """
    if type(subdivisions) is not int or subdivisions <= 0:
        raise ValueError("positive integer subdivisions required")
    boundaries, square, patterns, histories = _setup(
        mass, stiffness, square, modes, counts, times, loads, readout, force,
        projection, decay, mass_per_s, stiffness_s)
    knots = set(map(_exact, knots_s))
    if type(max_split) is not int or max_split < 1:
        raise ValueError("positive integer max_split required")
    if interpolation_target_m is not None:
        target = _exact(interpolation_target_m)
        if target <= 0:
            raise ValueError("positive interpolation target required")
    result = []
    for inputs, cache in histories:
        times, _, _, f, _, d, *_ = inputs
        if any(not times[0] <= t <= times[-1] for t in knots):
            raise ValueError("drive must cover inserted knots")
        reports, rows, cuts = _history_rows(boundaries, square, patterns, inputs, cache)
        if rows:
            pieces = [piece for pair in zip(times, times[1:])
                      for piece in _partition(pair, subdivisions)]
            if knots:
                grid = sorted(knots.union(*pieces))
                pieces = list(zip(grid, grid[1:]))

            def propagate(grid, checkpoints=None):
                return _bounds(square, d, rows, times, f, grid, tau, bits,
                               Q(), Q(), waveform=True, local=local, checkpoints=checkpoints)

            edges, values, curvature = propagate(pieces)
            if interpolation_target_m is not None:
                refined, parents = _refine(pieces, curvature, target, max_split)
                if len(refined) > len(pieces):
                    edges, values, child = propagate(refined, edges if restart else None)
                    if curvature.ndim == 2:
                        # Both passes bound the same exact frozen response.
                        curvature = np.minimum(child, curvature[:, parents])
            traces = iter(zip(values, curvature, strict=True))
            for c, (gap, errors) in cuts.items():
                waves = [_wave(edges, *next(traces), error) for error in errors]
                reports[c] = dict(cut_gap_lower_s2=gap, readout_error_m=errors, waveforms=waves)
        result.append({c: reports[c] for c in patterns})
    return result


def _refine(pieces, curvature, target, cap):
    worst = np.max(curvature, axis=0)
    refined, parents = [], []
    for i, (a, b) in enumerate(pieces):
        bound = worst[i] if curvature.ndim == 2 else worst
        ratio = bound*(b-a)**2/(8*target)
        # Smallest positive n with n² >= ratio, including exact squares.
        n = min(cap, 1+isqrt((ratio.numerator-1)//ratio.denominator)) if ratio else 1
        refined.extend(_partition((a, b), n))
        parents.extend([i]*n)
    return refined, parents


def _wave(edges, values, curvature, mechanical):
    # The mechanical allowance is uniform. Interpolating it unchanged
    # leaves just the frozen waveform to charge for curvature.
    samples = [(y-e-mechanical, y+e+mechanical) for y, e in values]
    if np.ndim(curvature) == 0:
        curvature = [curvature]*(len(edges)-1)
    extra = [c*(b-a)**2/8 for a, b, c in zip(edges[:-1], edges[1:], curvature, strict=True)]
    low, at = max((max(Q(), a, -b), t) for t, (a, b) in zip(edges, samples, strict=True))
    high = max(max(map(abs, left+right))+e
               for left, right, e in zip(samples[:-1], samples[1:], extra, strict=True))
    return dict(times_s=list(edges), samples_m=samples, interpolation_m=extra,
                peak_abs_m=(low, high), witness_s=at)


def waveform_range(waves, weights, interval_s):
    """Enclose a signed sum of scan_waveforms traces at one common time.

    Supply one constant weight per trace and a closed physical time
    interval, possibly a single instant. Different grids are allowed.
    Uses the parabolic chord allowance implied by scan_waveforms.
    The lower absolute peak is witnessed at witness_s.
    """
    from bisect import bisect_right

    start, end = map(_exact, interval_s)
    edges = {start, end}
    sources = []
    for wave, weight in zip(waves, weights, strict=True):
        times = list(map(_exact, wave["times_s"]))
        samples = [tuple(map(_exact, pair)) for pair in wave["samples_m"]]
        errors = list(map(_exact, wave["interpolation_m"]))
        if (len(times) < 2 or len(times) != len(samples) or len(times) != len(errors)+1
                or any(x >= y for x, y in zip(times, times[1:]))
                or any(a > b for a, b in samples) or any(e < 0 for e in errors)
                or not times[0] <= start <= end <= times[-1]):
            raise ValueError("require ordered enclosing waveforms covering the interval")
        edges.update(t for t in times if start < t < end)
        sources.append((times, samples, errors, _exact(weight)))
    if not sources:
        raise ValueError("at least one waveform required")
    edges = sorted(edges)
    if start == end:
        edges.append(end)

    def maximum(a, b, c):
        # Maximize a*(1-u)+b*u+c*u*(1-u) on [0,1].
        if abs(b-a) >= c:
            return max(a, b)
        return a+(b-a+c)**2/(4*c)

    maxima, witnessed = [], []
    for left, right in zip(edges, edges[1:]):
        # Each side bounds sign*sum from above on this common piece.
        for sign in (-1, 1):
            a = b = c = Q()
            for times, samples, errors, w in sources:
                j = min(bisect_right(times, left)-1, len(times)-2)
                h = times[j+1]-times[j]
                x, y = (left-times[j])/h, (right-times[j])/h
                k = sign*w
                p, q = k*samples[j][k > 0], k*samples[j+1][k > 0]
                e = 4*abs(k)*errors[j]
                a += p+(q-p)*x+e*x*(1-x)
                b += p+(q-p)*y+e*y*(1-y)
                c += e*(y-x)**2
            maxima.append(maximum(a, b, c))
            witnessed.extend([(max(Q(), -a), left), (max(Q(), -b), right)])
    low, at = max(witnessed)
    return dict(range_m=(-max(maxima[::2]), max(maxima[1::2])),
                peak_abs_m=(low, max(maxima)), witness_s=at)


def _layout(n, keep, prefix, width):
    if (any(type(x) is not int for x in (keep, prefix, width))
            or not 0 < prefix <= keep < n or width <= 0
            or (n-prefix) % width or (keep-prefix) % width):
        raise ValueError("require positive prefix and equal bands fitting spectrum and budget")


def rank_bands(square, force, projection, *, keep, prefix, width):
    """Propose a fixed-budget selection by summing step response bounds.

    Reserve prefix low modes. Partition the rest into equal bands of width
    and retain the largest scores up to keep modes total. Return boundaries
    for scan. This heuristic does not check cluster separation or account
    for cancellation, filtering or gate timing. Verify with scan.
    """
    n = len(square)
    _layout(n, keep, prefix, width)
    f = np.asarray(force, object)
    p = np.atleast_2d(np.asarray(projection, object))
    if f.ndim != 2 or len(f) < 2 or p.ndim != 2 or not len(p) or p.shape[1] != n or f.shape[1] != n:
        raise ValueError("require force knots and projections with one column per mode")
    f, p = (np.vectorize(_exact, otypes=[object])(x) for x in (f, p))
    k = np.array(list(map(_exact, square)), object)
    if min(k) <= 0 or any(a > b for a, b in zip(k, k[1:])):
        raise ValueError("positive ordered frequencies required")
    variation = abs(f[0])+abs(np.diff(f, axis=0)).sum(axis=0)
    envelope = 2*abs(p)*variation/k
    scores = {i: max(envelope[:, i:i+width].sum(axis=1)) for i in range(prefix, n, width)}
    chosen = set(sorted(scores, key=scores.get, reverse=True)[:(keep-prefix)//width])
    return _boundaries(chosen, range(prefix, n, width))


def _boundaries(chosen, starts):
    boundaries = []
    retained = True
    for i in starts:
        if (i in chosen) != retained:
            boundaries.append(i)
            retained = not retained
    return tuple(boundaries)


def signed_bands(terms, *, keep, prefix, width, quantum, exchanges=None):
    """Enumerate fixed-size band combinations for signed nominal readings.

    Each column is a mode, each row a scalar objective in the same unit.
    Minimize the largest absolute omitted sum on the nearest integer grid
    of the specified quantum. Time grows as a binomial coefficient. Return
    a proposal for scan and a uniform rounding allowance for these inputs.
    Set exchanges to consider exactly that many band replacements in the
    contiguous first keep modes. The low prefix is never exchanged.
    """
    terms = np.asarray(terms, object)
    if terms.ndim != 2:
        raise ValueError("require objective rows")
    return _select(terms[:, None, :], keep, prefix, width, quantum, exchanges, None)


def drive_bands(terms, *, keep, prefix, width, quantum, domain="ball", exchanges=None):
    """Select common modal bands over independent load histories.

    terms[objective, drive, mode] gives signed contributions on one
    common mode index set. For each objective, take the largest absolute
    omitted sum over the Euclidean unit ball or unit box of gains.
    Enumerate as for signed_bands. Return squared quantized peaks and
    the square of a uniform bound on the *unsquared* peak error.
    """
    if domain not in ("ball", "box"):
        raise ValueError("require ball or box")
    return _select(np.asarray(terms, object), keep, prefix, width, quantum, exchanges, domain)


def _select(terms, keep, prefix, width, quantum, exchanges, domain):
    from itertools import combinations, islice

    quantum = _exact(quantum)
    if terms.ndim != 3 or not terms.size or quantum <= 0:
        raise ValueError("require nonempty objective by drive by mode array and positive quantum")
    objectives, drives, n = terms.shape
    terms = terms.reshape(-1, n)
    _layout(n, keep, prefix, width)
    starts = range(prefix, n, width)
    omitted = (n-keep)//width
    groups = np.vectorize(_exact, otypes=[object])(terms[:, prefix:]).reshape(
        len(terms), len(starts), width).sum(axis=2)
    rounded = np.vectorize(lambda x: round(x/quantum), otypes=[object])(groups)
    totals = abs(rounded).sum(axis=1).reshape(objectives, drives)
    if domain == "ball":
        limit = max((totals*totals).sum(axis=1))
    else:
        limit = max(totals.sum(axis=1))
    if limit > np.iinfo(np.int64).max:
        raise ValueError("increase quantum to avoid integer overflow")
    scores = np.asarray(rounded.T, np.int64)

    def evaluate(sums):
        if domain is None:
            return abs(sums).max(axis=1)
        vectors = sums.reshape(len(sums), objectives, drives)
        norms = vectors*vectors if domain == "ball" else abs(vectors)
        return norms.sum(axis=2).max(axis=1)

    chosen = len(starts)-omitted
    if exchanges is not None and (type(exchanges) is not int or not 0 <= exchanges <= min(chosen, omitted)):
        raise ValueError("exchange count must fit the variable retained and omitted bands")
    winners, count = [], 0

    def record(peaks, choices):
        nonlocal count, winners
        for j in np.argsort(peaks, kind="stable")[:2]:
            winners.append((int(peaks[j]), choices(int(j))))
        winners = sorted(winners)[:2]
        count += len(peaks)

    if exchanges is None:
        choices = combinations(range(len(starts)), omitted)
        batch = max(1, 500000//(omitted*len(terms)))
        while block := list(islice(choices, batch)):
            peaks = evaluate(scores[np.asarray(block)].sum(axis=1))
            record(peaks, block.__getitem__)
    else:
        tail = range(chosen, len(starts))
        base = scores[chosen:].sum(axis=0)
        batch = max(1, 500000//((1+exchanges)*len(terms)))
        # Subtract newly retained contributions first. Every intermediate
        # remains a sum over a subset, so the overflow check still applies.
        choices = combinations(tail, exchanges)
        while block := list(islice(choices, batch)):
            remaining = base-scores[np.asarray(block, dtype=int)].sum(axis=1)
            for lost in combinations(range(chosen), exchanges):
                peaks = evaluate(remaining+scores[list(lost)].sum(axis=0))
                record(peaks, lambda j: lost+tuple(i for i in tail if i not in block[j]))
    best, winner = winners[0]
    retained = set(starts)-{starts[j] for j in winner}
    result = dict(boundaries=_boundaries(retained, starts), combinations=count)
    allowance = omitted*quantum/2
    second = winners[1][0] if len(winners) == 2 else None
    if domain is None:
        return dict(result, rounded_peak=best*quantum, allowance=allowance,
                    second_peak=second*quantum if second is not None else None)

    def squared(score):
        return (score if domain == "ball" else score**2)*quantum**2

    return dict(result, rounded_peak_squared=squared(best),
                allowance_squared=allowance**2*(drives if domain == "ball" else drives**2),
                second_peak_squared=squared(second) if second is not None else None)


def drive_envelope(intervals, *, domain="ball"):
    """Bound peak absolute omitted response for independent drive gains.

    intervals[drive, objective] gives (low, high) for one load history,
    e.g. flattened scan intervals_m. Each objective must use the same
    observation across drives. Gains multiply whole histories. Use the
    Euclidean unit ball or the unit box [-1, 1]^d. Return squared peak
    bounds and a lower witness (objective index and gain ray, to normalize
    in the chosen domain unless zero). Shared initial readings cancel.
    """
    boxes = np.asarray(intervals, object)
    if (boxes.ndim != 3 or boxes.shape[2] != 2 or not boxes.size
            or domain not in ("ball", "box")):
        raise ValueError("require drive by objective interval pairs and ball or box")
    boxes = np.vectorize(_exact, otypes=[object])(boxes)
    if np.any(boxes[:, :, 0] > boxes[:, :, 1]):
        raise ValueError("unordered response interval")

    def square(v):
        if domain == "ball":
            return sum(x*x for x in v)
        return sum(map(abs, v))**2

    def closest(row):
        return [max(a, min(Q(), b)) for a, b in row]

    # A ray through the closest point separates this interval box from
    # zero. For independent bounded gains use its componentwise signs.
    nearest = [closest(row) for row in boxes.transpose(1, 0, 2)]
    index = max(range(len(nearest)), key=lambda i: square(nearest[i]))
    ray = nearest[index]
    if domain == "box":
        ray = [(x > 0)-(x < 0) for x in ray]
    upper = max(square(abs(row).max(axis=1)) for row in boxes.transpose(1, 0, 2))
    return dict(peak_m2=(square(nearest[index]), upper), objective=index, gain_ray=ray)


def clock_drive_envelope(affine, *, domain="ball"):
    """Peak over drive gains and a single shared affine clock rectangle.

    Supply normalized affine_m rows flattened to shape (drives,
    objectives, 4) for the same gain family as drive_envelope. The lower
    witness is valid at the reported clock corner. Order is offset, rate,
    with -1 and +1 denoting the low and high endpoints respectively.
    """
    rows = np.asarray(affine, object)
    if rows.ndim != 3 or rows.shape[2] != 4 or not rows.size:
        raise ValueError("require drive by objective affine rows")
    center, offset, rate, radius = np.vectorize(_exact, otypes=[object])(rows).transpose(2, 0, 1)
    if (radius < 0).any():
        raise ValueError("nonnegative affine remainders required")
    corners = []
    # At any interior clock the affine vector is a convex combination
    # of the four corners with the same weights for every drive. The
    # uniform remainder box can be added at every corner before mixing.
    for u, v in ((-1, -1), (-1, 1), (1, -1), (1, 1)):
        y = center+u*offset+v*rate
        boxes = np.stack((y-radius, y+radius), axis=2)
        corners.append(dict(drive_envelope(boxes, domain=domain), clock_corner=(u, v)))
    witness = max(corners, key=lambda row: row["peak_m2"][0])
    upper = max(row["peak_m2"][1] for row in corners)
    return dict(witness, peak_m2=(witness["peak_m2"][0], upper))
