"""Classify low-pressure contact on dense BDF temperature interpolants."""
import math

import numpy as np


def _states(head, mean, variation, force, gap, initial, stretch, beta):
    """+1 closed, -1 open, 0 undecided. All temperatures before pressure recovery."""
    root = np.sqrt(head.k)
    factor = np.exp(beta*force)
    free = stretch*(mean*factor-initial)-gap
    slack = head.H@force-free
    # The supplied nonnegative force is the exact static solution for
    # a perturbed free overlap. Charge its full perturbation to the ball.
    target_slack = np.where(force > 0., 0., np.maximum(slack, 0.))
    uncertainty = abs(slack-target_slack)+stretch*factor*variation
    defect = np.linalg.norm(root*uncertainty)
    radius = 2*defect
    unknown = np.zeros(len(force), dtype=int)
    if np.any(mean <= variation):
        return unknown
    for _ in range(8):
        exponent = beta*(force+root*radius)
        if np.max(exponent) > 700:
            return unknown
        lipschitz = np.max(head.k*stretch*(mean+variation)*beta*np.exp(exponent))
        if lipschitz >= 1:
            return unknown
        if defect <= (1-lipschitz)*radius:
            radius = defect/(1-lipschitz)
            break
        radius = 1.1*defect/(1-lipschitz)
    else:
        return unknown
    slack_error = uncertainty + (np.linalg.norm(head.H*root, axis=1)+lipschitz/root)*radius
    return np.where(force > root*radius, 1, np.where(target_slack > slack_error, -1, 0))


def _split(coeff):
    left, right = [coeff[0]], [coeff[-1]]
    while len(coeff) > 1:
        coeff = .5*(coeff[1:]+coeff[:-1])
        left.append(coeff[0])
        right.append(coeff[-1])
    return np.array(left), np.array(right[::-1])


def classify(solution, evaluate, histories, resolution, head, gap, initial, stretch, beta, cells):
    """Interpolate transformed mean rises, degree at most five for BDF."""
    knots = np.linspace(0., 1., 6)
    basis = np.column_stack([math.comb(5,j)*knots**j*(1-knots)**(5-j) for j in range(6)])
    inverse = np.linalg.inv(basis)
    n = len(gap)
    names = ["open", "unresolved", "closed"]
    for a, b in zip(solution.t, solution.t[1:]):
        remaining = 2048
        values = solution.sol(a+(b-a)*knots)[:n*cells].reshape(n,cells,6).mean(axis=1)
        stack = [(a, b, inverse@values.T)]
        while stack:
            lo, hi, coeff = stack.pop()
            mid = lo+.5*(hi-lo)
            y = solution.sol(mid)
            centre = y[:n*cells].reshape(n,cells).mean(axis=1)
            variation = np.max(abs(coeff-centre), axis=0)
            state = _states(head, initial+centre, variation, evaluate(y), gap,
                            initial, stretch, beta)
            if (remaining and np.any(state == 0) and hi-lo > resolution
                    and lo < mid < hi and np.any(variation)):
                remaining -= 1
                left, right = _split(coeff)
                stack.extend([(mid,hi,right), (lo,mid,left)])
                continue
            for trace, status in zip(histories, state):
                label = names[status+1]
                if trace and trace[-1]["state"] == label:
                    trace[-1]["end_s"] = hi
                else:
                    trace.append(dict(start_s=lo, end_s=hi, state=label))
