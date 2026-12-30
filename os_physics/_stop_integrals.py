"""Integrate signed P2 contact fields in Bernstein form on equal-area triangles."""
import numpy as np

from .stop_bounds import _children, _positive


def pieces(blocks, depth, area):
    """Active areas for equal-area Bernstein triangles."""
    count = len(blocks)
    ids = np.arange(count)
    scale = area/count
    resolved = np.zeros((count, 2))
    children = _children()
    for level in range(depth+1):
        positive = blocks.min(axis=(1, 2)) >= 0.
        possible = blocks.max(axis=(1, 2)) > 0.
        resolved += scale*np.bincount(ids[positive & possible], minlength=count)[:, None]
        ids = ids[possible & ~positive]
        mixed = blocks[possible & ~positive]
        if not len(mixed):
            return resolved
        if level == depth:
            v = mixed.diagonal(axis1=1, axis2=2)
            # Barycentric products off the diagonal sum to at most 2/3.
            deviation = mixed-.5*(v[:, :, None]+v[:, None, :])
            guard = (2/3)*abs(deviation).max(axis=(1, 2))[:, None]
            for i, values in enumerate((v-guard, v+guard)):
                resolved[:, i] += scale*np.bincount(ids, _positive(values), minlength=count)
            return resolved
        blocks = (children @ mixed[:, None] @ children.transpose(0, 2, 1)).reshape(-1, 3, 3)
        ids = ids.repeat(4)
        scale *= .25


def intersection(first, second, depth, area):
    """Area of simultaneous strict positivity, retaining spatial registration."""
    scale = area/len(first)
    children = _children()
    total = 0.
    for level in range(depth+1):
        possible = (first.max(axis=(1, 2)) > 0.) & (second.max(axis=(1, 2)) > 0.)
        inside = possible & (first.min(axis=(1, 2)) >= 0.) & (second.min(axis=(1, 2)) >= 0.)
        total += scale*inside.sum()
        mixed = possible & ~inside
        if not mixed.any():
            return np.array([total, total])
        a, b = first[mixed], second[mixed]
        if level == depth:
            left, right = pieces(a, 0, len(a)*scale), pieces(b, 0, len(b)*scale)
            lower = np.maximum(0., left[:, 0]+right[:, 0]-scale)
            upper = np.minimum(left[:, 1], right[:, 1])
            return total+np.array([lower.sum(), upper.sum()])
        first, second = ((children @ field[:, None] @ children.transpose(0, 2, 1)).reshape(-1, 3, 3)
                         for field in (a, b))
        scale *= .25


def areas(position, velocity, depth, area):
    """Area of contact, and of contact advancing into the stop."""
    active = np.array([pieces(field, depth, area)[:, i].sum() for i, field in enumerate(position)])
    both = np.array([intersection(x, y, depth, area)[i] for i, (x, y) in enumerate(zip(position, velocity))])
    return active, both


def _quadrature():
    # Normalized area weights for products through total degree four.
    q, w = np.polynomial.legendre.leggauss(3)
    u, v = np.meshgrid(.5*(q+1), .5*(q+1))
    b = np.stack((1-u, u*(1-v), u*v), axis=-1).reshape(9, 3)
    return (b[:, :, None]*b[:, None, :]).reshape(9, 9).T, (.5*u*np.outer(w, w)).ravel()


_RULE, _WEIGHT = _quadrature()


def _closed(lo, hi, slow, fast):
    """Exact means on fully closed triangles. Bound pressure uncertainty in power."""
    def values(field):
        return field.reshape(-1, 9) @ _RULE
    a, b = values(lo), values(hi)
    pv = []
    for sign, speed in ((-1, slow), (1, fast)):
        # Positive penetration multiplies speed monotonically. Its uncertainty
        # sees either sign of speed. Bound that part using spatial controls.
        peak = abs(speed).max(axis=(1, 2))[:, None]
        pv.append(.5*((a+b)*values(speed)+sign*(b-a)*peak))
    return np.array([[a, b], [.5*a*a, .5*b*b], [values(slow), values(fast)], pv]).sum(axis=2) @ _WEIGHT


def _mixed(lo, hi, slow, fast):
    """Enclose unresolved cuts and do not assume a sign of normal velocity."""
    def mean(field):
        i, j = np.triu_indices(3)
        return field[:, i, j].mean(axis=1)
    lower = np.maximum(0., mean(lo))
    upper = mean(np.maximum(0., hi))
    extremes = np.array([np.minimum(0., slow.min(axis=(1, 2))),
                         np.maximum(0., fast.max(axis=(1, 2)))])
    # The right derivative at a face exactly touching may be nonzero.
    possible = pieces(hi, 0, len(hi))[:, 1]
    possible[~hi.any(axis=(1, 2))] = 1.
    return np.array([[lower, upper], [.5*lower**2, .5*mean(np.maximum(0., hi)**2)],
                     extremes*possible, extremes*upper]).sum(axis=2)


def integrate(position, velocity, depth, scale):
    """Rows are compression, energy, compression rate and stored power."""
    fields = np.concatenate((position, velocity))
    scale = scale/fields.shape[1]
    children = _children()
    total = np.zeros((4, 2))
    for level in range(depth+1):
        low, high = fields[:2]
        inside = (low.min(axis=(1, 2)) >= 0.) & (low.max(axis=(1, 2)) > 0.)
        if inside.any():
            total += scale*_closed(*fields[:, inside])
        mixed = (~inside) & (high.max(axis=(1, 2)) >= 0.)
        if not mixed.any():
            break
        fields = fields[:, mixed]
        if level == depth:
            total += scale*_mixed(*fields)
            break
        fields = (children @ fields[:, :, None] @ children.transpose(0, 2, 1)).reshape(4, -1, 3, 3)
        scale *= .25
    return total


def _first_moments(field):
    """Mean of each local barycentric coordinate times the quadratic form."""
    # E[lambda_i lambda_j lambda_k] = (1+[j=k])(1+[i=j]+[i=k])/60.
    row = field.sum(axis=2)+field.diagonal(axis1=1, axis2=2)
    return (row.sum(axis=1, keepdims=True)+2*row)/60.


def vertex_loads(position, depth, scale):
    """Resolve pressure times the three original vertex coordinates on a P2 face."""
    children = _children()
    scale /= len(children)
    result = np.zeros((3, 2))
    for side, field in enumerate(position):
        vertices = children
        weight = scale
        for level in range(depth+1):
            possible = field.max(axis=(1, 2)) > 0.
            mixed = possible & (field.min(axis=(1, 2)) < 0.)
            selected = possible if level == depth else possible & ~mixed
            if selected.any():
                # For unresolved cuts use the positive part after integration
                # below, or clip the Bernstein coefficients before it above.
                blocks = field[selected]
                if side:
                    blocks = np.maximum(0., blocks)
                values = np.maximum(0., _first_moments(blocks))
                result[:, side] += weight*np.einsum("ni,nij->j", values, vertices[selected])
            if level == depth or not mixed.any():
                break
            vertices = (children @ vertices[mixed, None]).reshape(-1, 3, 3)
            field = (children @ field[mixed, None] @ children.transpose(0, 2, 1)).reshape(-1, 3, 3)
            weight *= .25
    return result
