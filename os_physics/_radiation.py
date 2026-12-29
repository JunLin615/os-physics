"""Gray exterior P1 triangles facing a large black enclosure."""
import numpy as np
from scipy.sparse import diags

from . import _sparse
from .thermal import SIGMA


def _rule():
    # Duffy map. N_i*T^4 and N_i*N_j*T^3 have total degree five.
    x, a = np.polynomial.legendre.leggauss(4)
    y, b = np.polynomial.legendre.leggauss(3)
    u, t = np.meshgrid((x+1)/2, (y+1)/2, indexing="ij")
    v = t*(1-u)
    return np.stack((1-u-v, u, v), axis=-1).reshape(-1, 3), (np.outer(a, b)*(1-u)/2).ravel()


_SHAPE, _WEIGHTS = _rule()


def boundary(x, patch, count, faces, emissivity, surroundings_K):
    _, ids = patch(faces)
    env = np.asarray(surroundings_K, float)
    if env.ndim == 0:
        env = np.full(count, float(env))
    if (not 0 < emissivity <= 1 or env.shape != (count,) or not np.isfinite(env).all()
            or np.any(env <= 0)):
        raise ValueError("radiation requires 0 < emissivity <= 1 and positive surroundings_K per interval")
    a, b, c = x[ids].transpose(1, 0, 2)
    areas = np.linalg.norm(np.cross(b-a, c-a), axis=1)/2
    return ids, SIGMA*emissivity*areas[:, None]*_WEIGHTS, env, float(areas.sum())


def evaluate(patches, T, index, tangent=False):
    load = np.zeros_like(T)
    flows = []
    jac = None
    for ids, weights, env, _ in patches:
        temp = T[ids] @ _SHAPE.T
        bath = env[index]
        values = weights*(temp-bath)*(temp+bath)*(temp**2+bath**2)
        flows.append(float(values.sum()))
        np.add.at(load, ids, values @ _SHAPE)
        if tangent:
            blocks = np.einsum("fq,qi,qj->fij", 4*weights*temp**3, _SHAPE, _SHAPE)
            block = _sparse.matrix(ids, blocks, len(T))
            jac = block if jac is None else jac + block
    return load, flows, jac


def advance(patches, H, T, free, applied, index, storage=None, law=None, capacity=None, dt=None):
    """Update free nodes in place. Storage in W/K multiplies the increment."""
    if law:
        law.check(T)
    start = T.copy()
    linear = H if storage is None or capacity else H + diags(storage)

    def residual(temp, radiation):
        rhs = applied - H @ temp - radiation
        if law:
            rhs -= law.correction(temp, False) @ temp
        if capacity:
            # The midpoint capacity integrates an affine law exactly.
            rhs -= capacity.at((temp+start)/2)*(temp-start)/dt
        elif storage is not None:
            rhs -= storage*(temp-start)
        return rhs[free]

    for iteration in range(40):
        load, _, jac = evaluate(patches, T, index, tangent=True)
        rhs = residual(T, load)
        base = linear if jac is None else linear+jac
        if capacity:
            base = base + diags(capacity.at(T)/dt)
        if law:
            from scipy.sparse.linalg import splu
            if iteration == 0:
                _sparse.factor(base[free][:, free], "provide a thermal reference per body")
            # Temperature-dependent k adds a nonsymmetric rank-one term per element.
            matrix = (base + law.correction(T, True))[free][:, free]
            delta = splu(matrix.tocsc()).solve(rhs)
        else:
            direct = _sparse.factor(base[free][:, free], "check radiating area and thermal references")
            delta = direct(rhs)
        if np.max(abs(delta)/T[free]) <= 2e-13:
            T[free] += delta
            return iteration+1
        for j in range(30):
            trial = T.copy()
            trial[free] += delta * (0.5**j)
            if np.min(trial) <= 0:
                continue
            if law or capacity:
                try:
                    if law:
                        law.check(trial)
                    if capacity:
                        capacity.check(trial)
                except ValueError:
                    if j == 29:
                        raise
                    continue
            candidate = evaluate(patches, trial, index)[0]
            if np.linalg.norm(residual(trial, candidate)) < np.linalg.norm(rhs):
                T[:] = trial
                break
        else:
            break
    raise ValueError(f"thermal Newton solve unresolved at interval {index}, check heat scale and time step")
