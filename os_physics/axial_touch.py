"""Exact root counts for a prescribed scalar Hermite closure and a uniform gap band."""
from fractions import Fraction as Q

from .monitor_bracket import _number, _round


def _trim(p):
    while p and not p[-1]:
        p.pop()
    return p


def _derivative(p):
    return [i*p[i] for i in range(1, len(p))]


def _value(p, x):
    y = Q(0)
    for c in reversed(p):
        y = x*y+c
    return y


def _chain(p):
    chain = [p]
    b = _derivative(p)
    while b:
        a = chain[-1].copy()
        chain.append(b)
        while len(a) >= len(b):
            j, factor = len(a)-len(b), a[-1]/b[-1]
            for i, c in enumerate(b):
                a[j+i] -= factor*c
            _trim(a)
        b = [-c for c in a]
    return chain


def _side(p, x, direction):
    """Sign on the specified open side, including repeated roots."""
    factor = 1
    while p:
        v = _value(p, x)
        if v:
            return factor*(1 if v > 0 else -1)
        p, factor = _derivative(p), factor*direction
    return 0


def _variation(chain, x, direction):
    s = [_side(p, x, direction) for p in chain]
    return sum(a != b for a, b in zip(s, s[1:]))


def _span(p, h, k, depth):
    if not p:
        return dict(coincident=True, roots=[], duration_s=[0., 0.], impulse_N_s=[0., 0.])
    chains = [_chain(p)]
    while len(chains[-1][-1]) > 1:
        chains.append(_chain(chains[-1][-1]))
    primitive = [Q(0)]+[c/(i+1) for i, c in enumerate(p)]
    roots = []
    duration = work = uncertain = extra = Q(0)

    def count(chain, a, b):
        return _variation(chain, a, 1)-_variation(chain, b, -1)

    def record(a, b, n):
        multiplicity = (sum(not _value(chain[0], a) for chain in chains) if a == b
                        else sum(count(chain, a, b) for chain in chains))
        before = None if a == b == 0 else _side(p, a, -1 if a == b else 1)
        after = None if a == b == 1 else _side(p, b, 1 if a == b else -1)
        roots.append(dict(time_s=[_round(a*h, -1), _round(b*h)], distinct=n,
                          total_multiplicity=multiplicity, before=before, after=after))

    def visit(a, b, levels):
        nonlocal duration, work, uncertain, extra
        n = count(chains[0], a, b)
        if not n:
            if _side(p, a, 1) > 0:
                duration += b-a
                work += _value(primitive, b)-_value(primitive, a)
            return
        if not levels:
            record(a, b, n)
            uncertain += b-a
            # A root lies inside. Bound height by width times sup |p'|.
            extra += (b-a)**2*sum(map(abs, _derivative(p)))
            return
        mid = (a+b)/2
        visit(a, mid, levels-1)
        if not _value(p, mid):
            record(mid, mid, 1)
        visit(mid, b, levels-1)

    if not p[0]:
        record(Q(0), Q(0), 1)
    visit(Q(0), Q(1), depth)
    if not sum(p):
        record(Q(1), Q(1), 1)
    return dict(coincident=False, roots=roots,
                duration_s=[_round(duration*h, -1), _round((duration+uncertain)*h)],
                impulse_N_s=[_round(work*h*k, -1), _round((work+extra)*h*k)])


def solve(*, duration_s, penetration_m, velocity_m_s, stiffness_N_m, error_m=0, depth=40):
    """Bound positive closure duration and linear spring impulse on one segment."""
    h, k, e = map(_number, (duration_s, stiffness_N_m, error_m))
    if (not h or not k or type(depth) is not int or not 0 <= depth <= 96
            or any(not isinstance(a, list) or len(a) != 2 for a in (penetration_m, velocity_m_s))):
        raise ValueError("positive duration and stiffness, depth 0 to 96 and two endpoints required")
    a, b = (_number(x, True) for x in penetration_m)
    u, v = (_number(x, True)*h for x in velocity_m_s)

    def shifted(d):
        return _span(_trim([a+d, u, 3*(b-a)-2*u-v, 2*(a-b)+u+v]), h, k, depth)

    nominal = shifted(0)
    low, high = (shifted(-e), shifted(e)) if e else (nominal, nominal)
    return dict(nominal=nominal, lower_path=low, upper_path=high,
                duration_s=[low["duration_s"][0], high["duration_s"][1]],
                impulse_N_s=[low["impulse_N_s"][0], high["impulse_N_s"][1]])
