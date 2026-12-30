"""Rational equilibrium at a frozen overlap, with a slack error decomposition."""
from fractions import Fraction as Q

from ._crosshead_margin import _branch
from .monitor_bracket import _round


def _balance(head, free, proposal):
    def candidate(active):
        springs, response = _branch(head, active)
        shift, tilt, margins = response(free)
        forces = [k*m for k, m in zip(springs, margins)]
        slack = [Q(0) if k else m for k, m in zip(springs, margins)]
        return forces, slack, shift, tilt

    answer = candidate(proposal)
    if min(answer[0]+answer[1]) >= 0:
        return answer, True

    # Restart at zero, minimizing the strictly convex energy on
    # successively expanded faces of the nonnegative orthant.
    active = [False]*len(free)
    answer = candidate(active)
    while min(answer[1]) < 0:
        current, slack = answer[:2]
        active[slack.index(min(slack))] = True
        while True:
            answer = candidate(active)
            target = answer[0]
            if all(not include or f > 0 for include, f in zip(active, target)):
                break
            # The entering load initially increases by positive definiteness.
            # Stop at the first lower bound, dropping simultaneous ties.
            step = min(x/(x-y) for x, y in zip(current, target) if y <= 0 < x)
            current = [x+step*(y-x) for x, y in zip(current, target)]
            active = [x > 0 for x in current]
    return answer, False


def audit(head, row):
    free = list(map(Q, row["free_overlap_m"]))
    raw = list(map(Q, row["compression_N"]))
    (force, slack, u, theta), matched = _balance(head, free, raw)
    x = list(map(Q, map(float, head.x)))
    k = list(map(Q, map(float, head.k)))
    shift = sum(raw)/Q(head.support)
    tilt = sum(a*b for a, b in zip(raw, x))/Q(head.torsion)
    geometric = [shift+t*tilt+f/s-d for t, f, s, d in zip(x, raw, k, free)]
    assembled = [sum(Q(float(a))*f for a, f in zip(line, raw))-d
                 for line, d in zip(head.H, free)]
    shown = list(map(Q, row["signed_slack_m"]))

    def difference(a, b):
        return [float(i-j) for i, j in zip(a, b)]

    return dict(proposal_feasible=matched,
                state=["loaded" if f else "open" if d else "touch" for f, d in zip(force, slack)],
                compression_N=list(map(float, force)), clearance_m=list(map(float, slack)),
                translation_m=float(u), rotation_rad=float(theta),
                force_error_bound_N=_round(max(abs(f-g) for f, g in zip(raw, force))),
                force_contribution_m=difference(geometric, slack),
                assembly_contribution_m=difference(assembled, geometric),
                evaluation_contribution_m=difference(shown, assembled))
