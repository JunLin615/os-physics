"""Joint feasibility of noisy positions and velocities under bounded acceleration."""
from copy import deepcopy
from fractions import Fraction as Q

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

from .stop_motion import _table


def _node(t, p, v, dp, dv, acceleration, rounds, project):
    # LP coordinates z lie in [-1,1], ordered x0,v0,x1,v1,...
    center = [value for pair in zip(p, v) for value in pair]
    radius = [value for pair in zip(dp, dv) for value in pair]
    steps = [(b-a, (b-a)*limit) for a, b, limit in zip(t, t[1:], acceleration)]
    rows = {}

    def add(i, kind, sign, coeff, rhs, slope=Q(0)):
        start = 2*i
        c = sum(x*y for x, y in zip(coeff, center[start:start+4]))-rhs
        a = [x*y for x, y in zip(coeff, radius[start:start+4])]
        scale = max(abs(c), *map(abs, a))
        if scale:
            rows[i, kind, sign, slope] = ([x/scale for x in a], c/scale)

    def tangent(i, sign, slope):
        # s*(dx/h - (u+v)/2) <= J/4 + J*r²/4 - r*(v-u)/2
        # for every r. Tight at r=(v-u)/J.
        h, jump = steps[i]
        add(i, "mean", sign, [-sign/h, (-sign-slope)/2, sign/h, (-sign+slope)/2],
            jump*(1+slope*slope)/4, slope)

    for i, (_, jump) in enumerate(steps):
        for sign in (-1, 1):
            add(i, "jump", sign, [0, -sign, 0, sign], jump)
            tangent(i, sign, Q(0))

    def witness(z):
        x = [a+b*c for a, b, c in zip(center, radius, z)]
        valid = True
        for i, (h, jump) in enumerate(steps):
            left, u, right, w = x[2*i:2*i+4]
            delta = w-u
            offset = (right-left)/h-(u+w)/2
            if abs(delta) > jump:
                valid = False
            elif abs(offset) > ((jump*jump-delta*delta)/(4*jump) if jump else 0):
                valid = False
                if jump:
                    tangent(i, 1 if offset > 0 else -1, delta/jump)
        if valid:
            return dict(status="feasible", penetration_m=list(map(str, x[::2])),
                        velocity_m_s=list(map(str, x[1::2])))

    def lower_bound(weights, objective=None):
        # A nonnegative combination is <= 0 at every feasible point.
        # Adding it to a linear objective gives a global minorant.
        linear = [Q(0)]*len(center)
        if objective:
            j, sign = objective
            linear[j] = sign
        constant = Q(0)
        evidence = []
        for (i, kind, sign, slope), (a, c), w in zip(rows, rows.values(), weights):
            if w <= 0:
                continue
            weight = Q(w)
            constant += c*weight
            for j, value in enumerate(a):
                linear[2*i+j] += value*weight
            evidence.append(dict(interval=i, kind=kind, sign=sign, slope=str(slope), weight=str(weight)))
        return constant-sum(map(abs, linear)), evidence

    def optimize(objective=None):
        n = len(center)
        entries, rhs = [], []
        for j, ((i, *_), (a, c)) in enumerate(rows.items()):
            entries.extend((j, 2*i+k, float(value)) for k, value in enumerate(a) if value)
            if not objective:
                entries.append((j, n, -1.))
            rhs.append(-float(c))
        r, col, values = zip(*entries)
        if objective:
            axis, sign = objective
            target = [0.]*n
            target[axis] = sign
            matrix = coo_matrix((values, (r, col)), shape=(len(rows), n))
            return linprog(target, matrix, rhs, bounds=(-1., 1.))
        matrix = coo_matrix((values, (r, col)), shape=(len(rows), n+1))
        return linprog([0.]*n+[1.], matrix, rhs, bounds=[(-1., 1.)]*n+[(None, None)])

    def check():
        found = witness([Q(0)]*len(center))
        if found:
            return dict(found, solves=0)
        for count in range(1, rounds+1):
            fit = optimize()
            if not fit.success:
                return dict(status="unresolved", solves=count, optimizer_status=int(fit.status))
            previous = len(rows)
            margin, evidence = lower_bound(-fit.ineqlin.marginals)
            if margin > 0:
                return dict(status="infeasible", normalized_margin=str(margin),
                            combination=evidence, solves=count)
            z = [Q(float(x)) for x in np.clip(fit.x[:-1], -1., 1.)]
            found = witness(z) or witness([x.limit_denominator() for x in z])
            if found:
                return dict(found, solves=count)
            if len(rows) == previous:
                break
        return dict(status="unresolved", solves=count)

    result = check()
    if project and result["status"] != "infeasible":
        bounds = []
        proposals = 0
        for axis, (c, r) in enumerate(zip(center, radius)):
            pair, duals = [], []
            for sign in (1, -1):
                bound, best = Q(-1), []
                if r:
                    for _ in range(rounds):
                        proposals += 1
                        fit = optimize((axis, sign))
                        if not fit.success:
                            break
                        value, _ = lower_bound(-fit.ineqlin.marginals, (axis, sign))
                        if value > bound:
                            bound = value
                            best = list(map(Q, -fit.ineqlin.marginals))
                        previous = len(rows)
                        witness(list(map(Q, np.clip(fit.x, -1., 1.))))
                        if len(rows) == previous:
                            break
                pair.append(c+sign*r*bound)
                duals.append(best)
            if pair[0] > pair[1]:
                # Adding the two minorants cancels their objectives.
                # New cuts append rows, so pad earlier proposals by zeros.
                weights = [Q(0)]*len(rows)
                for dual in duals:
                    for j, w in enumerate(dual):
                        weights[j] += max(0, w)
                margin, evidence = lower_bound(weights)
                if margin <= 0:
                    raise ArithmeticError("contradictory knot projections without certificate")
                return dict(status="infeasible", solves=result["solves"], projection_solves=proposals,
                            normalized_margin=str(margin), combination=evidence)
            pair = [_down(pair[0]), -_down(-pair[1])]
            bounds.append(pair)
        result.update(penetration_range_m=bounds[::2], velocity_range_m_s=bounds[1::2],
                      projection_solves=proposals)
    return result


def _down(value):
    from math import inf, nextafter

    rounded = float(value)
    return nextafter(rounded, -inf) if Q(rounded) > value else rounded


def _insert(t, p, v, dp, dv, acceleration, count):
    """Exact rational knots and redundant forward reachable boxes."""
    points = []
    limits = []
    for i, (left, right) in enumerate(zip(t, t[1:])):
        for j in range(count):
            dt = (right-left)*j/count
            jump = acceleration[i]*dt
            points.append((left+dt, p[i]+dt*v[i], v[i],
                           dp[i]+dt*(dv[i]+jump/2), dv[i]+jump))
            limits.append(acceleration[i])
    points.append((t[-1], p[-1], v[-1], dp[-1], dv[-1]))
    return (*zip(*points), limits)


def solve(times_s, penetration_m, velocity_m_s, acceleration_m_s2, *,
          node_error_m=None, velocity_error_m_s=None, rounds=12, project=False, subdivisions=1):
    """Test joint histories at six independent P2 nodes. Return exact evidence as fractions."""
    if type(subdivisions) is not int or subdivisions < 1:
        raise ValueError("positive integer subdivisions required")
    if type(project) is not bool:
        raise ValueError("project must be boolean")
    if type(rounds) is not int or rounds < 1:
        raise ValueError("positive integer rounds required")
    t = np.asarray(times_s)
    if t.ndim != 1 or len(t) < 2:
        raise ValueError("two or more times required")
    t = list(map(Q, _table(t, t.shape, "times_s")))
    if any(b <= a for a, b in zip(t, t[1:])):
        raise ValueError("strictly increasing times required")
    shape = (len(t), 6)
    p = _table(penetration_m, shape, "penetration_m")
    v = _table(velocity_m_s, shape, "velocity_m_s")
    dp = np.zeros(shape) if node_error_m is None else _table(node_error_m, shape, "node_error_m", True)
    dv = np.zeros(shape) if velocity_error_m_s is None else _table(velocity_error_m_s, shape, "velocity_error_m_s", True)
    a = _table(acceleration_m_s2, (len(t)-1, 6), "acceleration_m_s2", True)
    nodes = []
    cache = {}
    for columns in zip(p.T, v.T, dp.T, dv.T, a.T):
        key = tuple(tuple(map(Q, x)) for x in columns)
        if key not in cache:
            expanded = _insert(t, *key, subdivisions)
            cache[key] = _node(*expanded, rounds, project)
        nodes.append(deepcopy(cache[key]))
    states = {row["status"] for row in nodes}
    status = next(s for s in ("infeasible", "unresolved", "feasible") if s in states)
    result = dict(status=status, nodes=nodes)
    if subdivisions > 1:
        result.update(subdivisions=subdivisions, expanded_times_s=list(map(str, expanded[0])))
    return result
