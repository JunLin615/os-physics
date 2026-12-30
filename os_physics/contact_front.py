"""Independent spatial integration of a prescribed Coulomb endpoint return."""
import numpy as np

from .contact_heat import _positive
from .surface_contact import _interior


def integrate(nodes_m, faces, signed_Pa, trial_Pa, mu, kt_Pa_m, level=0):
    """P1 signed pressure and two-component trial shear in one planar chart.

    The endpoint loss is the cap times the irreversible increment. The
    trial field must be supplied, not inferred from past sample histories.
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
    from .overlap import _surface
    if (ids.ndim != 2 or ids.shape[1] != 3 or ids.dtype.kind not in "iu"
            or not len(ids) or ids.min() < 0 or ids.max() >= len(x)):
        raise ValueError("supply valid counterclockwise faces")
    _, _, areas = _surface(x, ids, 1)
    rule = _interior(level)
    force = np.zeros_like(x)
    loss = np.zeros_like(p)
    elastic = active = sliding = limit = 0.
    for face, area in zip(ids, areas):
        for tri in _positive(p[face]):
            N = rule @ tri
            patch = abs(np.linalg.det(tri))*area
            weight = patch/len(N)
            cap = mu*np.maximum(0., N @ p[face])
            stress = N @ trial[face]
            radius = np.linalg.norm(stress, axis=1)
            applied = np.minimum(radius, cap)
            stress *= (applied/np.where(radius > 0, radius, 1.))[:, None]
            force[face] += weight*(N.T @ stress)
            loss[face] += weight*(N.T @ (cap*(radius-applied)))/kt_Pa_m
            elastic += weight*(applied @ applied)/(2*kt_Pa_m)
            active += patch
            sliding += weight*np.count_nonzero(radius > cap)
            limit += weight*cap.sum()
    return dict(nodal_N=force.tolist(), nodal_loss_J=loss.tolist(),
                force_N=force.sum(axis=0).tolist(), loss_J=float(loss.sum()),
                stored_J=float(elastic), closed_m2=float(active),
                sliding_m2=float(sliding), shear_cap_N=float(limit))
