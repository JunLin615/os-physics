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


def evaluate(patches, T, index, tangent=False, cavities=()):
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
    for cavity in cavities:
        extra, _, block = cavity.evaluate(T, tangent)
        load += extra
        if tangent:
            jac = block if jac is None else jac+block
    return load, flows, jac


def advance(patches, H, T, free, applied, index, storage=None, law=None, capacity=None, dt=None, cavities=()):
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
        load, _, jac = evaluate(patches, T, index, tangent=True, cavities=cavities)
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
            candidate = evaluate(patches, trial, index, cavities=cavities)[0]
            if np.linalg.norm(residual(trial, candidate)) < np.linalg.norm(rhs):
                T[:] = trial
                break
        else:
            break
    raise ValueError(f"thermal Newton solve unresolved at interval {index}, check heat scale and time step")


class Cavity:
    """One diffuse radiosity per triangle, P1 temperature and local emission."""

    def __init__(self, x, patch, frame, faces, emissivity, source, power=10, seed=0, method="rays"):
        from .thermal import _enclosure

        _, self.ids = patch(faces)
        count = len(faces)
        eps = np.broadcast_to(np.asarray(emissivity, float), (count,))
        geometry = dict(frame=frame, vertices_m=x, triangles=faces, patch=list(range(count)),
                        power=power, seed=seed, method=method)
        pairs, report = _enclosure(nodes=list(range(count)), emissivity=eps,
                                   source=source, geometry=geometry)
        self.audit = report["geometry"]
        self.source = source
        self.area = np.asarray(self.audit["area_m2"])
        self.emission = SIGMA*self.area*eps
        self.exchange = np.zeros((count,count))
        for i,j,a in pairs:
            self.exchange[i,j] = self.exchange[j,i] = SIGMA*a
        self.exchange[np.diag_indices(count)] = -self.exchange.sum(axis=1)
        # Absorbed incident heat = local emitted heat - net outward exchange.
        self.incoming = np.diag(self.emission)+self.exchange

    def evaluate(self, T, tangent):
        ids = self.ids
        temp = T[ids] @ _SHAPE.T
        # Remove an arbitrary constant fourth power from both radiation terms.
        ref = temp[0,0]
        values = (temp-ref)*(temp+ref)*(temp**2+ref**2)*_WEIGHTS
        mean = values.sum(axis=1)
        local = self.emission[:,None]*(values @ _SHAPE)
        local -= (self.incoming @ mean)[:,None]/3
        load = np.zeros_like(T)
        np.add.at(load, ids, local)
        outward = -self.exchange @ mean
        if not tangent:
            return load, outward, None
        from scipy.sparse import csr_matrix
        weights = 4*temp**3*_WEIGHTS
        blocks = np.einsum("f,fq,qi,qj->fij", self.emission, weights, _SHAPE, _SHAPE)
        jac = _sparse.matrix(ids, blocks, len(T))
        rows = np.repeat(np.arange(len(ids)),3)
        index = (rows,ids.ravel())
        shape = (len(ids),len(T))
        distribute = csr_matrix((np.full(len(rows),1/3),index),shape=shape)
        derivative = csr_matrix(((weights @ _SHAPE).ravel(),index),shape=shape)
        return load, outward, jac-distribute.T @ csr_matrix(self.incoming) @ derivative

    def net_to(self, T, starts):
        """Signed transfers between contiguous groups after gray reflections."""
        temp = T[self.ids] @ _SHAPE.T
        ref = temp[0, 0]
        mean = ((temp-ref)*(temp+ref)*(temp**2+ref**2)) @ _WEIGHTS
        # First sum over recipients, then over emitters. A common offset
        # in fourth power cancels because the exchange areas are symmetric.
        columns = np.add.reduceat(self.exchange, starts, axis=1)
        outgoing = np.add.reduceat(mean[:, None]*columns, starts, axis=0)
        return outgoing-outgoing.T

    def report(self, T):
        load, outward, _ = self.evaluate(T,False)
        nodes = np.unique(self.ids)
        mean = (T[self.ids] @ _SHAPE.T)**4 @ _WEIGHTS
        emitted = self.emission*mean
        absorbed = self.incoming @ mean
        return dict(source=self.source, geometry=self.audit, outward_W=outward.tolist(),
                    emitted_W=emitted.tolist(), absorbed_W=absorbed.tolist(),
                    nodes=nodes.tolist(), nodal_outward_W=load[nodes].tolist(),
                    balance_W=float(load.sum()))


def _subdivide(ids, n, size):
    """Conforming barycentric surface grid. Shared edge keys use global node IDs."""
    from scipy.sparse import csr_matrix

    vertices = {}
    faces = []
    for tri in ids:
        def vertex(i,j):
            key = tuple(sorted((node,w) for node,w in zip(tri,(n-i-j,i,j)) if w))
            return vertices.setdefault(key,len(vertices))

        for i in range(n):
            for j in range(n-i):
                a,b,c = vertex(i,j),vertex(i+1,j),vertex(i,j+1)
                faces.append([a,b,c])
                if i+j+1 < n:
                    faces.append([b,vertex(i+1,j+1),c])
    rows,cols,data = zip(*((index,node,w/n) for key,index in vertices.items() for node,w in key))
    return np.asarray(faces), csr_matrix((data,(rows,cols)),shape=(len(vertices),size))


class RefinedCavity:
    """Use the transpose of P1 interpolation for conservative load restriction."""

    def __init__(self, x, patch, frame, faces, emissivity, subdivisions, **spec):
        _, self.ids = patch(faces)
        self.n = subdivisions
        refined, self.P = _subdivide(self.ids,self.n,len(x))
        self.subfaces_m = (self.P @ x)[refined]
        eps = np.broadcast_to(np.asarray(emissivity,float),(len(faces),))
        self.inner = Cavity(self.P @ x,lambda f: (None,f),frame,refined,
                            np.repeat(eps,self.n**2),**spec)

    def _sum(self, values):
        return np.reshape(values,(len(self.ids),self.n**2)).sum(axis=1)

    def evaluate(self, T, tangent):
        load, watts, jac = self.inner.evaluate(self.P @ T,tangent)
        return self.P.T @ load, self._sum(watts), self.P.T @ jac @ self.P if tangent else None

    def net_to(self, T, starts):
        return self.inner.net_to(self.P @ T, starts*self.n**2)

    def report(self, T):
        fine = self.inner.report(self.P @ T)
        load = np.zeros(self.P.shape[0])
        load[fine["nodes"]] = fine["nodal_outward_W"]
        nodes = np.unique(self.ids)
        power = (self.P.T @ load)[nodes]
        totals = {key:self._sum(fine[key]).tolist() for key in ("emitted_W","absorbed_W","outward_W")}
        return dict(source=fine["source"],geometry=fine["geometry"],nodes=nodes.tolist(),
                    nodal_outward_W=power.tolist(), balance_W=float(power.sum()),
                    subdivisions=self.n, subfaces_m=self.subfaces_m.tolist(),
                    subface_outward_W=fine["outward_W"],**totals)


def cavity(x, patch, frame, subdivisions=1, **spec):
    if type(subdivisions) is not int or subdivisions < 1:
        raise ValueError("use positive integer cavity subdivisions")
    if subdivisions == 1:
        return Cavity(x,patch,frame,**spec)
    return RefinedCavity(x,patch,frame,subdivisions=subdivisions,**spec)
