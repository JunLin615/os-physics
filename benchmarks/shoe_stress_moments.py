"""Carry incoming and trial shear uncertainty to weighted slip integrals."""
from fractions import Fraction as Q

from os_physics.slip_work import _bounds, _root
from .shoe_centroid_meter import staged
from .shoe_joint_hull import _rounding


def _norm(v):
    return _root(sum(x*x for x in v))[1]


def _radius(cells, center):
    return _norm([max(c-lo, hi-c) for (lo, hi), c in zip(cells, center, strict=True)])


def perturbation(chord, cells=None):
    """Construct an admissible reference and a work error for smooth weights.

    If |f| <= M and total variation <= V, the error is at most
    constant*M + variation*V in J/m², including both storage endpoints.
    """
    a, b = map(Q, chord["cap_Pa"])
    k = Q(chord["stiffness_Pa_m"])
    lo, hi = map(Q, chord["interval"])
    if cells is None:
        cells = list(map(_rounding, chord["initial_Pa"]))
    s = tuple(map(Q, chord["initial_Pa"]))
    if sum(x*x for x in s) > a*a or any(not l <= x <= r for x, (l, r) in zip(s, cells)):
        s = tuple(max(l, min(Q(), r)) for l, r in cells)
        if sum(x*x for x in s) > a*a:
            return None
    v = tuple(map(Q, chord["change_Pa"]))
    dv = _radius(map(_rounding, v), v)
    # Monotonicity of the normal cone in a common moving disk gives
    # |delta stress(t)| <= |delta stress(0)| + t |delta trial|.
    radius = _radius(cells, s)+hi*dv
    left, right = (a+(b-a)*x for x in (lo, hi))
    power = (hi-lo)*(radius*_norm(v)+(left+right)*dv/2)
    constant = (power+(left+right)*radius)/k
    variation = max(left, right)*radius/k
    return s, constant, variation


def conditioned(row, area, weights, cells=None):
    """Necessary conditions without a stored direction interval."""
    chord = row["chord"]
    reference = perturbation(chord, cells)
    if reference is None:
        return "outside_initial_cell", None
    s, constant, variation = reference
    v = tuple(map(Q, chord["change_Pa"]))
    a, b = map(Q, chord["cap_Pa"])
    k = Q(chord["stiffness_Pa_m"])
    lo, hi = map(Q, chord["interval"])
    profile = []
    bounds, _ = _bounds(s, v, a, b, k, lo, hi, 8, profile)
    lower, upper = staged(row, area)
    left, right = max(bounds[0]-constant, lower), min(bounds[1]+constant, upper)
    if left > right:
        return ("below" if upper < bounds[0]-constant else "above"), None
    # Normalized local time s lies in [0,1] with variation one.
    first = [Q(), Q()]
    for l, r, low, high in profile:
        mass = (r-l)*(a+(b-a)*(l+r)/2)
        integral = ((l-lo)*mass+(r-l)**2*(3*a+(b-a)*(l+2*r))/6)/(k*(hi-lo))
        first[0] += low*integral
        first[1] += high*integral
    times = (max(Q(), (first[0]-constant-variation)/right),
             min(Q(1), (first[1]+constant+variation)/left))
    # D is represented by elevated cubic controls. For each j=0..3
    # the variation of s^j/D is <= 1/d + sup |D'|/d².
    d = min(weights)
    derivative = 3*max(abs(x-y) for x, y in zip(weights, weights[1:]))
    error = (constant/d+variation*(1/d+derivative/d**2))/left
    return "overlap", (times, (left, right), profile, error)
