"""Find instantaneous capacity changes on a fixed bipartite material graph."""
from fractions import Fraction as Q

from .shoe_work_overlap import _flow


def crossings(rates, pairs):
    """Interior corners of the minimum of all affine rate cuts on [0,1]."""
    if not pairs:
        return set()
    lines = {((i, "sink") if i[0] else ("source", i)): (Q(a), Q(b))
             for i, (a, b) in rates.items()}
    if any(a < 0 or b < 0 for a, b in lines.values()):
        raise ValueError("nonnegative endpoint rates required")
    big = 1+sum(max(a, b) for a, b in lines.values())

    def at(line, t):
        return line[0]*(1-t)+line[1]*t

    def active(t):
        graph = {key: at(line, t) for key, line in lines.items()}
        graph.update(dict.fromkeys(pairs, big))
        value, residual = _flow(graph)
        seen = {"source"}
        todo = ["source"]
        while todo:
            for j, capacity in residual[todo.pop()].items():
                if capacity and j not in seen:
                    seen.add(j)
                    todo.append(j)
        cut = [line for (i, j), line in lines.items() if i in seen and j not in seen]
        result = tuple(sum((line[k] for line in cut), Q()) for k in (0, 1))
        if at(result, t) != value:
            raise ArithmeticError("minimum rate cut mismatch")
        return result

    start, end = active(Q()), active(Q(1))
    todo = [(Q(), Q(1), start, end)]
    values = {Q(): start[0], Q(1): end[1]}
    while todo:
        lo, hi, a, b = todo.pop()
        # A common minimum cut at the two endpoints stays optimal throughout.
        if at(a, lo) == at(b, lo) or at(a, hi) == at(b, hi):
            continue
        x = (b[0]-a[0])/(b[0]-a[0]+a[1]-b[1])
        if not lo < x < hi:
            raise ArithmeticError("invalid cut crossing")
        mid = active(x)
        values[x] = at(mid, x)
        if values[x] < at(a, x):
            # A strictly cheaper line separates the two known ones.
            todo.extend(((lo, x, a, mid), (x, hi, mid, b)))
    # A line strictly cheaper at x can be optimal only at that point
    # when several cuts tie there. Keep all queried values and remove
    # only collinear samples of the resulting piecewise affine function.
    samples = sorted(values)
    return {x for l, x, r in zip(samples, samples[1:], samples[2:])
            if (values[x]-values[l])*(r-x) != (values[r]-values[x])*(x-l)}


def switches(rows, spans, left, right):
    pairs = {(i, j) for i, j, a, b, _ in spans if a <= left and right <= b}
    safe = {(i, j) for i, j, a, b, kind in spans
            if a <= left and right <= b and kind == "inside"}
    rates = {}
    for i in {i for pair in pairs for i in pair}:
        rates[i] = (Q(), Q())
        for a, b, u, v in rows[i]["rate"]:
            if a <= left and right <= b:
                rates[i] = tuple(u+(v-u)*(t-a)/(b-a) for t in (left, right))
                break
    cuts = crossings(rates, pairs)
    if pairs != safe:
        cuts.update(crossings(rates, safe))
    return {left+(right-left)*x for x in cuts}
