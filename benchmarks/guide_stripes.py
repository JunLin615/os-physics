"""Fixed transverse contact strips with one error budget per contrast."""
from fractions import Fraction as Q
from math import isqrt

from .guide_area import affordable, bins
from .guide_airy import F, bisect, controls_of, face_pair


def split(row, t):
    """de Casteljau split at an arbitrary rational observation boundary."""
    left, right = [], []
    while row:
        left.append(row[0])
        right.append(row[-1])
        row = [a+t*(b-a) for a, b in zip(row, row[1:])]
    return left, right[::-1]


def intervals(panels, edges, sign, ratios):
    pos = Q()
    index = 0
    for (width, end, total, _), k in zip(panels, ratios, strict=True):
        stop = pos+width
        z, t = sign*end, sign*total
        z[0] -= 1
        t[0] -= 1
        z, t = controls_of(z), controls_of(t)
        while pos < stop:
            right = min(stop, edges[index+1])
            fraction = (right-pos)/(stop-pos)
            u, z = split(z, fraction)
            v, t = split(t, fraction)
            yield index, right-pos, u, v, k
            pos = right
            if pos == edges[index+1]:
                index += 1


def pieces(panels, edges, sign, depth, ratios):
    for index, width, u, v, k in intervals(panels, edges, sign, ratios):
        for lo, hi, q, w in bins(u, v, width, depth):
            if lo > 0:
                yield index, w, True, (1+k)*lo**2+k*(max(Q(), q)/(1+k))**2
            elif hi < 0:
                yield index, w, False, hi**2
            else:
                yield index, w, False, None if hi <= 0 else Q()


def positive_mean(row, depth):
    """Jensen lower and Bernstein convex-combination upper, split on ambiguity."""
    if min(row) < 0 < max(row) and depth:
        left, right = [positive_mean(r, depth-1) for r in bisect(row)]
        return [(x+y)/2 for x, y in zip(left, right)]
    return [max(Q(), sum(row))/len(row), sum(max(Q(), x) for x in row)/len(row)]


def radius(square):
    scale = 1 << 100
    root = isqrt(int(square*scale**2))
    return F*Q(root+(root**2 < square*scale**2), scale)


def work(panels, edges, sign, gap, weights, depth, ratios):
    """Pair positive dual pressure with piecewise constant virtual motion."""
    trial = [[Q(), Q()] for _ in weights]
    integrated_ratios = [Q() for _ in weights]
    for k, width, _, t, ratio in intervals(panels, edges, sign, ratios):
        integrated_ratios[k] += width*ratio
        for j, bound in enumerate(positive_mean(t, depth)):
            trial[k][j] += F*width*bound*ratio/(1+ratio)
    joint_radius = radius(gap*sum(d*w*w for d, w in zip(integrated_ratios, weights)))
    independent = [Q(), Q()]
    center = [Q(), Q()]
    forces = []
    for (lo, hi), width, weight in zip(trial, integrated_ratios, weights):
        r = radius(gap*width)
        forces.append([max(Q(), lo-r), hi+r])
        for totals, values in ((independent, forces[-1]), (center, (lo, hi))):
            for j, value in enumerate(sorted(weight*x for x in values)):
                totals[j] += value
    joint = [max(independent[0], center[0]-joint_radius),
             min(independent[1], center[1]+joint_radius)]
    return dict(forces_N=forces, independent_N=independent, joint_N=joint,
                radius_N=joint_radius, separate_radius_N=sum(
                    abs(w)*radius(gap*d) for w, d in zip(weights, integrated_ratios)))


def contrast(rows, gap, rates):
    """Bound a signed linear combination of unnormalized contact areas."""
    center = Q()
    increase, decrease = [], []
    for index, w, active, cost in rows:
        rate = rates[index]
        if active:
            center += rate*w
        if not rate or (cost is None and gap == 0):
            continue
        # A flip changes the objective by |rate| per unit area.
        items = increase if (rate > 0) != active else decrease
        items.append(((cost or Q())/abs(rate), w*abs(rate)))
    return [center-affordable(decrease, gap), center+affordable(increase, gap)]


def front_intervals(rows, gap):
    """Pack disjoint open strips each requiring a change of contact state."""
    from collections import deque

    # The two costs exclude a wholly open or wholly engaged strip,
    # respectively. One budget per exclusion, not per bin.
    window = deque()
    left = right = Q()
    costs = [Q(), Q()]
    found = []
    for _, width, active, price in rows:
        right += width
        index = int(not active)
        # At zero gap a nonpositive trial is inactive almost everywhere.
        cost = Q(1) if price is None and gap == 0 else width*(price or Q())
        costs[index] += cost
        window.append((width, index, cost))
        if min(costs) <= gap:
            continue
        while window:
            w, j, amount = window[0]
            if costs[j]-amount <= gap:
                break
            costs[j] -= amount
            left += w
            window.popleft()
        found.append([left, right])
        left = right
        costs = [Q(), Q()]
        window.clear()
    return found


def stripes(panels, gap, cuts, weights, depth, *, include_work=False, ratios=None,
            include_fronts=False):
    edges = [Q(), *map(Q, cuts), Q(1)]
    widths = [b-a for a, b in zip(edges, edges[1:])]
    weights = list(map(Q, weights))
    if (len(widths) != len(weights) or min(widths) <= 0 or gap < 0
            or type(depth) is not int or depth < 0):
        raise ValueError("increasing interior cuts, one weight per strip, nonnegative gap and depth")
    if any(w <= 0 for w, *_ in panels) or sum(w for w, *_ in panels) != 1:
        raise ValueError("positive panel widths must sum to one")
    pairs = [(Q(1), Q(1))]*len(panels) if ratios is None else list(map(face_pair, ratios))
    if len(pairs) != len(panels):
        raise ValueError("one positive stiffness ratio per panel required")
    output = []
    for sign, ratios in zip((1, -1), zip(*pairs)):
        rows = list(pieces(panels, edges, sign, depth, ratios))
        rates = [w/d for w, d in zip(weights, widths)]
        joint = contrast(rows, gap, rates)
        bounds = []
        separate = [Q(), Q()]
        for i, (weight, width) in enumerate(zip(weights, widths)):
            unit = [Q()] * len(widths)
            unit[i] = 1/width
            interval = contrast(rows, gap, unit)
            bounds.append(interval)
            for j, value in enumerate(sorted(weight*x for x in interval)):
                separate[j] += value
        output.append(dict(fractions=bounds, independent=separate, joint=joint))
        if include_fronts:
            output[-1]["mixed_intervals"] = front_intervals(rows, gap)
        if include_work:
            output[-1]["work"] = work(panels, edges, sign, gap, weights, depth, ratios)
    return output


if __name__ == "__main__":
    import argparse
    import json
    from .guide_panels import study

    config = dict(cuts=["1/2", "11/20", "3/5"], weights=[0, -1, 1, 0], depth=5)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", action="store_true")
    args = parser.parse_args()
    if args.work:
        config["include_work"] = True
    for order in ((5, 8) if args.work else (5, 8, 12)):
        data = study(order, cuts=("3/8", "5/8"), shared=True, strips=config)
        print(json.dumps(data, default=str, allow_nan=False), flush=True)
