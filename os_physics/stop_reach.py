"""Joint feasibility of noisy positions and velocities under bounded acceleration."""
from fractions import Fraction as Q

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

from .stop_motion import _table


def _node(t, p, v, dp, dv, acceleration, rounds):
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

    def contradiction(weights):
        # A nonnegative combination must have minimum <= 0 over the box.
        linear = [Q(0)]*len(center)
        constant = Q(0)
        evidence = []
        for (i, kind, sign, slope), (a, c), w in zip(rows, rows.values(), weights):
            if w <= 0:
                continue
            weight = Q(float(w))
            constant += c*weight
            for j, value in enumerate(a):
                linear[2*i+j] += value*weight
            evidence.append(dict(interval=i, kind=kind, sign=sign, slope=str(slope), weight=str(weight)))
        margin = constant-sum(map(abs, linear))
        if margin > 0:
            return dict(status="infeasible", normalized_margin=str(margin), combination=evidence)

    found = witness([Q(0)]*len(center))
    if found:
        return dict(found, solves=0)
    for count in range(1, rounds+1):
        n = len(center)
        entries, rhs = [], []
        for j, ((i, *_), (a, c)) in enumerate(rows.items()):
            entries.extend((j, 2*i+k, float(value)) for k, value in enumerate(a) if value)
            entries.append((j, n, -1.))
            rhs.append(-float(c))
        r, col, values = zip(*entries)
        matrix = coo_matrix((values, (r, col)), shape=(len(rows), n+1))
        fit = linprog([0.]*n+[1.], matrix, rhs, bounds=[(-1., 1.)]*n+[(None, None)])
        if not fit.success:
            return dict(status="unresolved", solves=count, optimizer_status=int(fit.status))
        previous = len(rows)
        proof = contradiction(-fit.ineqlin.marginals)
        if proof:
            return dict(proof, solves=count)
        z = [Q(float(x)) for x in np.clip(fit.x[:-1], -1., 1.)]
        found = witness(z) or witness([x.limit_denominator() for x in z])
        if found:
            return dict(found, solves=count)
        if len(rows) == previous:
            break
    return dict(status="unresolved", solves=count)


def solve(times_s, penetration_m, velocity_m_s, acceleration_m_s2, *,
          node_error_m=None, velocity_error_m_s=None, rounds=12):
    """Test joint histories at six independent P2 nodes. Return exact evidence as fractions."""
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
    nodes = [_node(t, *(list(map(Q, x)) for x in columns), rounds) for columns in zip(p.T, v.T, dp.T, dv.T, a.T)]
    states = {row["status"] for row in nodes}
    status = next(s for s in ("infeasible", "unresolved", "feasible") if s in states)
    return dict(status=status, nodes=nodes)
