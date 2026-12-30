"""Independent spatial integration of a prescribed Coulomb endpoint return."""
import numpy as np

from .contact_heat import _positive
from .surface_contact import _interior


def _fraction(margins):
    """Fraction of a triangle where every affine margin is nonnegative."""
    polygon = np.eye(3)
    for margin in margins:
        values = polygon @ margin
        if np.all(values >= 0):
            continue
        if np.max(values) <= 0:
            return 0.
        cut = []
        for i, v in enumerate(values):
            w = values[i-1]
            if (w < 0 < v) or (v < 0 < w):
                part = w/(w-v)
                cut.append((1-part)*polygon[i-1]+part*polygon[i])
            if v >= 0:
                cut.append(polygon[i])
        polygon = np.asarray(cut)
    return sum(abs(np.linalg.det(polygon[[0, j-1, j]])) for j in range(2, len(polygon)))


def _stick(trial, cap, axes, radius):
    # The disk is convex in (stress, cap). Vertex feasibility implies
    # stick throughout, including constant fields exactly on the rim.
    if np.all(np.linalg.norm(trial, axis=1) <= cap):
        return 1., 1.
    projection = axes @ trial.T
    return _fraction(radius*cap-projection), _fraction(cap-projection)


def integrate(nodes_m, faces, signed_Pa, trial_Pa, mu, kt_Pa_m, level=0, *, directions=None, history=()):
    """P1 signed pressure and two-component trial shear in one planar chart.

    The endpoint loss is the cap times the irreversible increment. The
    trial field must be supplied. With history, supply zero-anchor trial
    fields throughout. Each earlier (signed_Pa, trial_Pa) pair is replayed
    at this step's material coordinates in chronological order.
    """
    x = np.asarray(nodes_m, float)
    ids = np.asarray(faces)
    p = np.asarray(signed_Pa, float)
    trial = np.asarray(trial_Pa, float)
    if (x.ndim != 2 or x.shape[1] != 2 or p.shape != (len(x),) or trial.shape != x.shape
            or not all(np.isfinite(v).all() for v in (x, p, trial))
            or not 0 <= mu < np.inf or not 0 < kt_Pa_m < np.inf
            or type(level) is not int or level < 0):
        raise ValueError("check planar nodes, affine pressure, trial shear, mu, stiffness and level")
    previous = []
    for pressure, stress in history:
        pressure, stress = np.asarray(pressure, float), np.asarray(stress, float)
        if (pressure.shape != p.shape or stress.shape != trial.shape
                or not np.isfinite(pressure).all() or not np.isfinite(stress).all()):
            raise ValueError("history requires finite pressure and trial fields on the same nodes")
        previous.append((pressure, stress))
    from .overlap import _surface
    if (ids.ndim != 2 or ids.shape[1] != 3 or ids.dtype.kind not in "iu"
            or not len(ids) or ids.min() < 0 or ids.max() >= len(x)):
        raise ValueError("supply valid counterclockwise faces")
    _, _, areas = _surface(x, ids, 1)
    if directions is not None:
        if type(directions) is not int or directions < 3:
            raise ValueError("directions must be an integer of at least three")
        angle = (2*np.pi/directions)*np.arange(directions)
        axes = np.column_stack((np.cos(angle), np.sin(angle)))
        inner = np.cos(np.pi/directions)
        stick_lo = stick_hi = 0.
    rule = _interior(level)
    force = np.zeros_like(x)
    loss = np.zeros_like(p)
    elastic = active = sliding = limit = 0.
    for face, area in zip(ids, areas):
        for tri in _positive(p[face]):
            N = rule @ tri
            patch = abs(np.linalg.det(tri))*area
            if directions is not None:
                low, high = _stick(tri @ trial[face], mu*np.maximum(0., tri @ p[face]), axes, inner)
                stick_lo += patch*low
                stick_hi += patch*high
            weight = patch/len(N)
            cap = mu*np.maximum(0., N @ p[face])
            # Rebuild the anchor at the current quadrature coordinates.
            # Open points reset to the earlier relative displacement.
            returned = last = 0.
            for pressure, field in previous:
                bound = mu*np.maximum(0., N @ pressure[face])
                old = returned+N @ (field[face]-last)
                last = field[face]
                size = np.linalg.norm(old, axis=1)
                scale = np.minimum(size, bound)/np.where(size > 0, size, 1.)
                returned = old*scale[:, None]
            stress = returned+N @ (trial[face]-last)
            radius = np.linalg.norm(stress, axis=1)
            applied = np.minimum(radius, cap)
            stress *= (applied/np.where(radius > 0, radius, 1.))[:, None]
            force[face] += weight*(N.T @ stress)
            loss[face] += weight*(N.T @ (cap*(radius-applied)))/kt_Pa_m
            elastic += weight*(applied @ applied)/(2*kt_Pa_m)
            active += patch
            sliding += weight*np.count_nonzero(radius > cap)
            limit += weight*cap.sum()
    row = dict(nodal_N=force.tolist(), nodal_loss_J=loss.tolist(),
               force_N=force.sum(axis=0).tolist(), loss_J=float(loss.sum()),
               stored_J=float(elastic), closed_m2=float(active),
               sliding_m2=float(sliding), shear_cap_N=float(limit))
    if directions is not None:
        row.update(directions=directions, stick_inner_m2=float(stick_lo),
                   stick_outer_m2=float(stick_hi),
                   sliding_interval_m2=[float(active-stick_hi), float(active-stick_lo)])
        if not 0 <= stick_lo <= stick_hi <= active:
            row["unresolved"] = "check roundoff in polygon areas"
    return row
