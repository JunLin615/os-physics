"""Replay P1 pressure and tangential history across a planar remesh."""
import numpy as np

from . import overlap
from .contact_front import integrate
from .contact_heat import _positive


def _fronts(fields):
    pieces = [np.eye(3)]
    for p in fields:
        split = []
        for tri in pieces:
            values = tri @ p
            if values.min() < 0 < values.max():
                for sign in (1., -1.):
                    split.extend(cut @ tri for cut in _positive(sign*values))
            else:
                split.append(tri)
        pieces = split
    return pieces


def _rotate(triangles):
    """Cyclic order from the lexicographically first material point."""
    first = np.lexsort((triangles[:, :, 1], triangles[:, :, 0]), axis=1)[:, 0]
    return (first[:, None]+np.arange(3)) % 3


def _mesh(nodes, faces, pairs, canonical):
    x = np.asarray(nodes, float)
    f = np.asarray(faces)
    if (x.ndim != 2 or x.shape[1] != 2 or not np.isfinite(x).all()
            or f.ndim != 2 or f.shape[1] != 3 or f.dtype.kind not in "iu"
            or not len(f) or f.min() < 0 or f.max() >= len(x)
            or isinstance(pairs, str) or len(pairs) != len(f)
            or any(not isinstance(k, str) or not k.strip() for k in pairs)):
        raise ValueError("finite chart, valid faces and material pair ID per face required")
    if canonical:
        f = np.take_along_axis(f, _rotate(x[f]), axis=1)
    return x, f, *overlap._surface(x, f, 1)


def remesh(old_m, old_faces, old_pairs, history, new_m, new_faces, new_pairs,
           signed_Pa, trial_Pa, mu, kt_Pa_m, level=0, *, tolerance=1e-10, canonical=False,
           duffy_order=None):
    """One ramp step on a new triangulation of the same material chart.

    Supply chronological (signed_Pa, zero-anchor trial_Pa) nodal pairs
    on the old mesh. Axes, material partners and law must be unchanged.
    Set canonical=True to start every face and intersection triangle
    at its lexicographically first vertex before pressure clipping.
    Set duffy_order as in contact_front.integrate for weighted quadrature.
    Return new nodal tangential force and current interval loss only.
    """
    if type(canonical) is not bool:
        raise ValueError("canonical must be boolean")
    if (not 0 <= tolerance < 1 or not 0 <= mu < np.inf or not 0 < kt_Pa_m < np.inf
            or type(level) is not int or level < 0):
        raise ValueError("check relative coverage tolerance, friction, stiffness and level")
    x, a, left, inva, sa = _mesh(old_m, old_faces, old_pairs, canonical)
    y, b, right, invb, sb = _mesh(new_m, new_faces, new_pairs, canonical)
    states = [(overlap._array(p, (len(x),), "pressure"), overlap._array(t, x.shape, "trial"))
              for p, t in history]
    if not states:
        raise ValueError("supply at least one earlier state")
    pressure = overlap._array(signed_Pa, (len(y),), "pressure")
    trial = overlap._array(trial_Pa, y.shape, "trial")
    ca, cb = np.zeros_like(sa), np.zeros_like(sb)
    cells, rejected = [], []
    for i, j in overlap._pairs(left, right):
        for area, tri in overlap._clip(left[i], right[j]):
            ca[i] += area
            cb[j] += area
            if old_pairs[i] != new_pairs[j]:
                rejected.append(dict(source=i, target=j, area_m2=float(area)))
            else:
                cells.append((i, j, area, tri))
    old = overlap._coverage(sa, ca, tolerance)
    new = overlap._coverage(sb, cb, tolerance)
    result = dict(old=old, new=new, rejected=rejected)
    if rejected or old["uncovered_faces"] or new["uncovered_faces"]:
        return dict(result, unresolved="changed pair or incomplete material coverage")

    nodal = np.zeros_like(y)
    loss, release = np.zeros((2, len(y)))
    stored = opened = closed = 0.
    count = 0
    for i, j, area, tri in cells:
        if canonical:
            tri = tri[_rotate(tri[None])[0]]
        A = overlap._shape(left[i], inva[i], tri)
        B = overlap._shape(right[j], invb[j], tri)
        previous = [(A @ p[a[i]], A @ t[a[i]]) for p, t in states]
        for cut in _fronts([p for p, _ in previous]):
            # Use the unit triangle even for slender intersection cells.
            scale = 2*area*abs(np.linalg.det(cut))
            if not scale:
                continue
            N = cut @ B
            row = integrate([[0., 0.], [1., 0.], [0., 1.]], [[0, 1, 2]],
                            N @ pressure[b[j]], N @ trial[b[j]], mu, kt_Pa_m, level,
                            history=[(cut @ p, cut @ t) for p, t in previous],
                            release=True, entry=True, ramp=True, duffy_order=duffy_order)
            nodal[b[j]] += scale*(N.T @ row["nodal_N"])
            loss[b[j]] += scale*(N.T @ row["nodal_loss_J"])
            release[b[j]] += scale*(N.T @ row["nodal_opening_loss_J"])
            stored += scale*row["stored_J"]
            opened += scale*row["opened_m2"]
            closed += scale*row["closed_m2"]
            count += 1
    return dict(result, pieces=count, nodal_N=nodal.tolist(), force_N=nodal.sum(axis=0).tolist(),
                nodal_loss_J=loss.tolist(), nodal_opening_loss_J=release.tolist(),
                loss_J=float(loss.sum()), opening_loss_J=float(release.sum()),
                stored_J=float(stored), opened_m2=float(opened), closed_m2=float(closed))
