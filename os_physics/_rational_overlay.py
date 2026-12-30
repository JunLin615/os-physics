"""Small-grid rational control for whole-cell temperature transfer."""
from fractions import Fraction as Q
from math import prod

import numpy as np

from ._material_stress import _bary
from ._thermal_regions import _det


def volumes(cells):
    # _grid has already verified that each simplex is one sixth of a box.
    return [prod(Q(b)-Q(a) for a, b in zip(row.min(axis=0), row.max(axis=0)))/6
            for row in cells]


class Overlay:
    def __init__(self, source, target):
        self.source = volumes(source)
        self.target = volumes(target)
        self.left = self.source.copy()
        self.right = self.target.copy()
        self.count = 0
        self.minimum = None

    def cut(self, i, j, source, target, *, exact=False):
        from .thermal_overlap import _pieces

        bary = np.array([_bary(target, tuple(map(Q, p))) for p in source])
        for u, v in _pieces(np.eye(4, dtype=int)*Q(1), bary):
            fraction = abs(_det(u))
            if not fraction:
                continue
            volume = fraction*self.source[i]
            if volume != abs(_det(v))*self.target[j]:
                raise ArithmeticError("inconsistent rational intersection volumes")
            self.left[i] -= volume
            self.right[j] -= volume
            self.count += 1
            if self.minimum is None or volume < self.minimum:
                self.minimum = volume
            if exact:
                yield u, v, fraction
                continue
            share = float(fraction)
            if not float(volume) or not share or not float(volume/self.target[j]):
                raise ArithmeticError("nonzero rational overlap underflows floating weights")
            yield np.asarray(u, float), np.asarray(v, float), share

    def check(self):
        if any(self.left) or any(self.right) or self.minimum is None:
            raise ArithmeticError("incomplete rational source or target coverage")
        return dict(pieces=self.count, min_piece_m3=float(self.minimum),
                    source_cells=len(self.left), target_cells=len(self.right))


def region(vertices, target, candidates, source, cells, temperatures):
    """Reverse clip a normalized target subtetrahedron, integrating P1 and P1²."""
    from .thermal_overlap import _pieces

    a = np.array([[Q(float(x)) for x in row] for row in vertices])
    a /= a.sum(axis=1, keepdims=True)
    xyz = a @ np.vectorize(Q, otypes=[object])(target)
    parent = volumes([target])[0]
    expected = abs(_det(a))*parent
    if not float(expected):
        raise ArithmeticError("thermal region volume underflows")
    total = first = second = Q()
    count = 0
    for i in candidates:
        bary = np.array([_bary(source[i], p) for p in xyz])
        values = np.array([Q(temperatures[k]) for k in cells[i]])
        cell_volume = volumes([source[i]])[0]
        for u, v in _pieces(a, bary):
            volume = abs(_det(v))*cell_volume
            if volume != abs(_det(u))*parent:
                raise ArithmeticError("inconsistent thermal region volumes")
            if not volume:
                continue
            count += 1
            f = v @ values
            s = sum(f)
            total += volume
            first += volume*s/4
            second += volume*(s*s+f @ f)/20
    if total != expected:
        raise ArithmeticError("incomplete rational thermal region")
    mean = first/total
    variance = second/total-mean**2
    if variance < 0 or (variance and not float(variance)):
        raise ArithmeticError("unrepresentable thermal region variance")
    return dict(volume_m3=float(total), centroid_m=[float(v/4) for v in xyz.sum(axis=0)],
                rise_K=_checked(mean, "region mean"), variance_K2=float(variance), coverage_error=0.,
                rational_pieces=count)


def _sparse(entries, shape):
    from scipy.sparse import coo_matrix

    keys, values = [], []
    for key, value in entries.items():
        if value:
            if not float(value):
                raise ArithmeticError("nonzero assembled moment underflows")
            keys.append(key)
            values.append(float(value))
    rows, cols = zip(*keys) if keys else ([], [])
    return coo_matrix((values, (rows, cols)), shape=shape).tocsr()


def assembled(sx, sc, tx, tc, axes, grid_shape, shape, temperature, pieces):
    """Accumulate all integrals as rationals before exporting sparse float matrices."""
    from collections import defaultdict
    from .thermal_overlap import _candidates

    overlay = Overlay(sx, tx)
    cross, gram, average, covariance = [defaultdict(Q) for _ in range(4)]
    source = np.full(shape[1], Q())
    rule = (np.eye(4, dtype=int)+1)*Q(1, 20)
    if temperature is not None:
        temp = np.array(list(map(Q, temperature)))
        means, squares = np.full((2, len(tc)), Q())
        centered = np.full((len(tc), 4), Q())
    for j, ids in enumerate(tc):
        for (r, c), value in np.ndenumerate(rule):
            gram[ids[r], ids[c]] += value*overlay.target[j]
    for i, xyz in enumerate(sx):
        source[sc[i]] += overlay.source[i]/4
        for j in _candidates(xyz, axes, grid_shape):
            block = np.full((4, 4), Q())
            for u, v, fraction in overlay.cut(i, j, xyz, tx[j], exact=True):
                volume = fraction*overlay.source[i]
                block += volume*(v.T @ rule @ u)
                if temperature is not None:
                    weight = volume/overlay.target[j]
                    f = u @ temp[sc[i]]
                    means[j] += weight*sum(f)/4
                    squares[j] += weight*(f @ rule @ f)
                    if pieces is not None:
                        if not float(weight):
                            raise ArithmeticError("nonzero stress weight underflows")
                        pieces[j].append((float(weight), np.asarray(v, float), np.asarray(f, float)))
            if not block.any():
                continue
            row = block.sum(axis=0)/overlay.target[j]
            local = block/overlay.target[j]-row/4
            for (r, c), value in np.ndenumerate(block):
                cross[tc[j, r], sc[i, c]] += value
                covariance[4*j+r, sc[i, c]] += local[r, c]
            for c, value in enumerate(row):
                average[j, sc[i, c]] += value
            if temperature is not None:
                centered[j] += local @ temp[sc[i]]
    audit = overlay.check()
    if not audit["min_piece_m3"] or any(not float(x) for x in source):
        raise ArithmeticError("nonzero volume underflows")
    result = dict(cross_m3=_sparse(cross, shape), gram_m3=_sparse(gram, (shape[0], shape[0])),
                  cell_mean=_sparse(average, (len(tc), shape[1])),
                  cell_covariance=_sparse(covariance, (4*len(tc), shape[1])),
                  source_m3=np.asarray(source, float), rational_coverage=dict(audit, exact_moments=True),
                  source_coverage_error=np.zeros(len(sc)), target_coverage_error=np.zeros(len(tc)))
    if temperature is not None:
        rhs = [Q() for _ in range(shape[0])]
        for (i, j), mass in cross.items():
            rhs[i] += mass*temp[j]
        result["_projection"] = gram, rhs, source @ temp
        variance = squares-means**2
        if any(x < 0 or (x and not float(x)) for x in variance):
            raise ArithmeticError("unrepresentable thermal cell variance")
        export = np.vectorize(_checked, otypes=[float])
        result.update(cell_mean_K=export(means, "cell mean"), cell_variance_K2=np.asarray(variance, float),
                      cell_covariance_K=export(centered, "cell covariance"))
    return result


def projection_audit(system, result, capacity, fit, before, after):
    """Certify the returned binary vector against the unrounded P1 equations."""
    from math import isqrt
    from .monitor_bracket import _round

    gram, rhs, stored = system
    x = list(map(Q, result))
    volume = [Q() for _ in x]
    residual = rhs.copy()
    for (i, j), mass in gram.items():
        volume[i] += mass
        residual[i] -= mass*x[j if fit else i]
    if sum(rhs) != stored or min(volume) <= 0:
        raise ArithmeticError("inconsistent exact projection mass")
    # G >= D/5 on each tetrahedron, D = diag(G 1). Hence
    # ||error||_D <= 5 ||residual||_{D^-1}. Lumped G = D uses factor 1.
    if fit:
        square = 25*sum(r*r/d for r, d in zip(residual, volume))/min(volume)
        # Avoid overflowing or underflowing the squared error in binary64.
        scale = Q(2)**(60+(square.denominator.bit_length()-square.numerator.bit_length())//2)
        scaled = square*scale**2
        root = isqrt(int(scaled))
        bound = _round((root+(root*root < scaled))/scale)
    else:
        bound = _round(max(abs(r)/d for r, d in zip(residual, volume)))
    capacity = Q(capacity.item() if isinstance(capacity, np.generic) else capacity)
    initial = capacity*stored
    delta = -capacity*sum(residual)
    return dict(nodal_error_upper_K=bound,
                returned_heat_change_J=[_round(delta, -1), _round(delta)],
                source_account_error_upper_J=_round(abs(Q(before)-initial)),
                target_account_error_upper_J=_round(abs(Q(after)-initial-delta)))


def _checked(value, name):
    try:
        result = float(value)
    except OverflowError as error:
        raise ArithmeticError(f"{name} overflows") from error
    if value and not result:
        raise ArithmeticError(f"{name} underflows")
    return result


def _eliminate(gram, rhs):
    """Exact symmetric elimination of a small positive definite P1 mass."""
    rows = [{} for _ in rhs]
    for (i, j), value in gram.items():
        if i <= j and value:
            rows[i][j] = value
    x = rhs.copy()
    for i, row in enumerate(rows):
        pivot = row.pop(i, Q())
        if pivot <= 0:
            raise ArithmeticError("expected positive projection pivot")
        x[i] /= pivot
        for j, entry in row.items():
            x[j] -= entry*x[i]
            factor = entry/pivot
            for k, other in row.items():
                if k >= j:
                    rows[j][k] = rows[j].get(k, Q())-factor*other
        rows[i] = {j: entry/pivot for j, entry in row.items()}
    for i in reversed(range(len(rows))):
        x[i] -= sum(entry*x[j] for j, entry in rows[i].items())
    return x


def project(system, capacity, fit):
    """Round the exact projected field once, then integrate that binary vector."""
    gram, rhs, stored = system
    volume = [Q() for _ in rhs]
    for (i, _), mass in gram.items():
        volume[i] += mass
    x = _eliminate(gram, rhs) if fit else [r/d for r, d in zip(rhs, volume)]
    if sum(d*v for d, v in zip(volume, x)) != stored:
        raise ArithmeticError("inconsistent rational heat integral")
    result = np.array([_checked(v, "projected temperature") for v in x])
    capacity = Q(capacity.item() if isinstance(capacity, np.generic) else capacity)
    before = _checked(capacity*stored, "source heat")
    after = _checked(capacity*sum(d*Q(v) for d, v in zip(volume, result)), "target heat")
    return result, before, after
