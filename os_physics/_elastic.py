"""Rotated positive-definite elasticity in work-conjugate engineering notation."""
from functools import lru_cache

import numpy as np


def stiffness(spec):
    if not isinstance(spec,dict) or set(spec) not in (
            {"axes","stiffness_Pa"},{"axes","E_Pa","nu","G_Pa"}):
        raise ValueError("give elasticity axes and either stiffness_Pa or E_Pa, nu, G_Pa")
    axes = np.asarray(spec["axes"],float)
    if (axes.shape != (3,3) or not np.isfinite(axes).all()
            or not np.allclose(axes @ axes.T,np.eye(3),atol=1e-10,rtol=0)
            or np.linalg.det(axes) < 0):
        raise ValueError("elasticity axes must be right-handed orthonormal rows")
    general = "stiffness_Pa" in spec
    values = np.asarray(spec["stiffness_Pa"] if general else
                        [spec[k] for k in ("E_Pa","nu","G_Pa")],float)
    if values.shape != ((6,6) if general else (3,3)) or not np.isfinite(values).all():
        raise ValueError("use finite 6x6 elastic stiffness or three orthotropic triples")
    return _rotate(tuple(axes.ravel()),tuple(values.ravel()))


@lru_cache(maxsize=256)
def _rotate(orientation, values):
    axes = np.reshape(orientation,(3,3))
    if len(values) == 36:
        local = np.reshape(values,(6,6))
        if not np.allclose(local,local.T,rtol=1e-12,atol=0):
            raise ValueError("elastic stiffness must be symmetric")
        local = .5*(local+local.T)
    else:
        E,nu,G = np.reshape(values,(3,3))
        if np.any(E <= 0) or np.any(G <= 0):
            raise ValueError("orthotropic E_Pa and G_Pa must be positive")
        # nu_ij measures contraction along j when loaded along i.
        compliance = np.diag(1/np.r_[E,G])
        for i in range(3):
            j = (i+1)%3
            compliance[i,j] = compliance[j,i] = -nu[i]/E[i]
        try:
            local = np.linalg.inv(compliance)
        except np.linalg.LinAlgError as exc:
            raise ValueError("singular orthotropic compliance") from exc
    try:
        np.linalg.cholesky(local)
    except np.linalg.LinAlgError as exc:
        raise ValueError("elastic stiffness must be positive definite") from exc

    # Each column maps one unit global engineering strain to material axes.
    tensors = np.zeros((6,3,3))
    for i in range(3):
        j = (i+1)%3
        tensors[i,i,i] = 1
        tensors[i+3,i,j] = tensors[i+3,j,i] = .5
    e = axes @ tensors @ axes.T
    transform = np.vstack((np.diagonal(e,axis1=1,axis2=2).T,
                           2*e[:,[0,1,2],[1,2,0]].T))
    D = transform.T @ local @ transform
    if not np.isfinite(D).all():
        raise ValueError("unresolved rotated stiffness")
    return (D+D.T)*.5
