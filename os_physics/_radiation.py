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

    def __init__(self, x, patch, frame, faces, emissivity, source, power=10, seed=0, method="rays",
                 surroundings_K=None, emissivity_law=None, escape_fractions=None, port_directions=None,
                 allow_dark_ports=False, intervals=None):
        from .view_factors import solve as trace

        _, self.ids = patch(faces)
        count = len(faces)
        self.base = np.broadcast_to(np.asarray(emissivity, float), (count,))
        self.source = source
        self.bath = surroundings_K
        self.ports = np.atleast_1d(np.asarray([] if self.bath is None else self.bath, float))
        self.schedule = None
        if self.ports.ndim == 2:
            if (intervals is None or len(self.ports) != intervals or not intervals
                    or not self.ports.shape[1] or not np.isfinite(self.ports).all()
                    or self.ports.min() <= 0):
                raise ValueError("give positive finite surroundings_K rows per times_s interval")
            self.schedule = self.ports
            self.at(0)
        if type(allow_dark_ports) is not bool or (allow_dark_ports and self.bath is None):
            raise ValueError("use boolean allow_dark_ports with surroundings_K")
        if self.bath is not None and (self.ports.ndim != 1 or not len(self.ports)
                                      or not np.isfinite(self.ports).all() or min(self.ports) <= 0):
            raise ValueError("give positive finite surroundings_K")
        if escape_fractions is not None and self.bath is None:
            raise ValueError("escape_fractions needs surroundings_K")
        if port_directions is not None and (escape_fractions is not None or
                np.shape(port_directions) != (len(self.ports), 3)):
            raise ValueError("give one port_directions vector per bath instead of escape_fractions")
        self.audit = trace(frame=frame, vertices_m=x, triangles=faces, patch=list(range(count)),
                           power=power, seed=seed, method=method, port_directions=port_directions, allow_escape=self.bath is not None)
        self.area = np.asarray(self.audit["area_m2"])
        self.factors = np.asarray(self.audit["view_factors"])
        self.areas = self.area
        if self.bath is not None:
            m = len(self.ports)
            if port_directions is not None:
                escape = np.asarray(self.audit["port_escape"])
            else:
                shares = (np.ones((count, 1)) if escape_fractions is None
                          else np.asarray(escape_fractions, float))
                if (shares.shape != (count, m) or not np.isfinite(shares).all() or shares.min() < 0
                        or np.max(abs(shares.sum(axis=1)-1)) > 1e-13):
                    raise ValueError("escape_fractions must partition each face escape over all ports")
                escape = np.asarray(self.audit["escape"])[:, None]*shares
            aperture = self.area @ escape
            if min(aperture) <= 0 and not allow_dark_ports:
                raise ValueError("no sampled escape to surroundings, check opening or increase power")
            self.factors = np.pad(self.factors, ((0, m), (0, m)))
            self.factors[:count, count:] = escape
            self.factors[count:, :count] = np.divide(
                self.area[:, None]*escape, aperture, where=aperture > 0,
                out=np.zeros_like(escape)).T
            if allow_dark_ports:
                self.audit["unsampled_ports"] = np.flatnonzero(aperture == 0).tolist()
            self.areas = np.append(self.area, aperture)
            self.audit["port_area_m2"] = aperture.tolist()
        self.active = np.flatnonzero(self.areas > 0)
        self.law = emissivity_law
        self.tables = []
        if self.law is not None:
            laws = self.law if isinstance(self.law, list) else [self.law]*count
            if len(laws) != count:
                raise ValueError("one emissivity_law per triangle")
            for law, base in zip(laws, self.base):
                if law is None:
                    self.tables.append(None)
                    continue
                if not isinstance(law, dict) or set(law) != {"temperature_K", "scale"}:
                    raise ValueError("give emissivity_law temperature_K and scale")
                knots = np.asarray(law["temperature_K"], float)
                scale = np.asarray(law["scale"], float)
                if (knots.ndim != 1 or len(knots) < 2 or scale.shape != knots.shape
                        or not np.isfinite(knots).all() or not np.isfinite(scale).all()
                        or knots[0] <= 0 or min(np.diff(knots)) <= 0
                        or min(scale) <= 0 or max(scale)*base > 1):
                    raise ValueError("give positive temperature_K and scale keeping emissivity in (0,1]")
                self.tables.append((knots, scale, np.r_[0., np.diff(scale)/np.diff(knots), 0.]))
        self._exchange(self.base)

    def at(self, interval):
        if self.schedule is not None:
            self.ports = self.schedule[interval]
            self.bath = self.ports.tolist()

    def _exchange(self, eps):
        from .thermal import _enclosure

        size = len(self.areas)
        # Eliminate zero-area ports only for radiosity. Restore the full
        # ordering in the exchange matrix, even when the entire sky is hidden.
        active = self.active
        pairs, _ = _enclosure(nodes=active.tolist(), area_m2=self.areas[active],
                              view_factors=self.factors[np.ix_(active, active)],
                              emissivity=np.append(eps, np.ones(len(self.ports)))[active],
                              source=self.source)
        self.eps = eps
        self.emission = SIGMA*self.area*eps
        matrix = np.zeros((size, size))
        for i, j, a in pairs:
            i, j = active[i], active[j]
            matrix[i, j] = matrix[j, i] = SIGMA*a
        matrix[np.diag_indices(size)] = -matrix.sum(axis=1)
        self.exchange = matrix[:len(eps), :len(eps)]
        self.full = matrix
        self.external = matrix[:len(eps), len(eps):]
        self.incoming = np.diag(self.emission)+self.exchange

    def _update(self, T):
        if self.law is not None:
            t = T[self.ids].mean(axis=1)
            factors = np.ones_like(t)
            slope = np.zeros_like(t)
            for i, table in enumerate(self.tables):
                if table is not None:
                    knots, scale, derivative = table
                    factors[i] = np.interp(t[i], knots, scale)
                    slope[i] = derivative[np.searchsorted(knots, t[i], side="right")]
            self._exchange(self.base*factors)
            return slope/factors

    def _reference(self, temp):
        if len(self.active) == len(self.ids):
            return temp[0, 0]
        return self.ports[self.active[len(self.ids)]-len(self.ids)]

    def _offset(self, ref):
        return (self.ports-ref)*(self.ports+ref)*(self.ports**2+ref**2)

    def evaluate(self, T, tangent):
        ids = self.ids
        temp = T[ids] @ _SHAPE.T
        # Remove an arbitrary constant fourth power from both radiation terms.
        sensitivity = self._update(T)
        ref = self._reference(temp)
        values = (temp-ref)*(temp+ref)*(temp**2+ref**2)*_WEIGHTS
        mean = values.sum(axis=1)
        local = self.emission[:,None]*(values @ _SHAPE)
        incident = self.external @ self._offset(ref)
        local -= (self.incoming @ mean+incident)[:,None]/3
        load = np.zeros_like(T)
        np.add.at(load, ids, local)
        outward = -self.exchange @ mean-incident
        if not tangent:
            return load, outward, None
        from scipy.sparse import csr_matrix
        weights = 4*temp**3*_WEIGHTS
        blocks = np.einsum("f,fq,qi,qj->fij", self.emission, weights, _SHAPE, _SHAPE)
        if sensitivity is not None:
            # Varying epsilon changes local emission and absorption, and
            # injects (E-G) d(eps) into the reflected radiosity system.
            blocks += (local*sensitivity[:, None])[:, :, None]/3
        jac = _sparse.matrix(ids, blocks, len(T))
        rows = np.repeat(np.arange(len(ids)),3)
        index = (rows,ids.ravel())
        shape = (len(ids),len(T))
        distribute = csr_matrix((np.full(len(rows),1/3),index),shape=shape)
        derivative = csr_matrix(((weights @ _SHAPE).ravel(),index),shape=shape)
        if sensitivity is not None:
            derivative += diags(sensitivity*outward/self.emission) @ distribute
        return load, outward, jac-distribute.T @ csr_matrix(self.incoming) @ derivative

    def net_to(self, T, starts):
        """Signed transfers between contiguous groups after gray reflections."""
        temp = T[self.ids] @ _SHAPE.T
        self._update(T)
        ref = self._reference(temp)
        mean = ((temp-ref)*(temp+ref)*(temp**2+ref**2)) @ _WEIGHTS
        # First sum over recipients, then over emitters. A common offset
        # in fourth power cancels because the exchange areas are symmetric.
        starts = np.r_[starts, len(mean)+np.arange(len(self.ports))]
        columns = np.add.reduceat(self.full, starts, axis=1)
        outgoing = np.add.reduceat(np.r_[mean, self._offset(ref)][:, None]*columns, starts, axis=0)
        return outgoing-outgoing.T

    def report(self, T):
        load, outward, _ = self.evaluate(T,False)
        nodes = np.unique(self.ids)
        mean = (T[self.ids] @ _SHAPE.T)**4 @ _WEIGHTS
        emitted = self.emission*mean
        absorbed = self.incoming @ mean
        extra = {}
        if self.bath is not None:
            absorbed += self.external @ (self.ports**4)
            if len(self.ports) > 1:
                extra["port_net_W"] = self.net_to(T, np.array([0]))[:, 1:].sum(axis=0).tolist()
            extra.update(surroundings_K=self.bath, surroundings_out_W=float(outward.sum()))
        if self.law is not None:
            extra["emissivity"] = self.eps.tolist()
        return dict(source=self.source, geometry=self.audit, outward_W=outward.tolist(), **extra,
                    emitted_W=emitted.tolist(), absorbed_W=absorbed.tolist(),
                    nodes=nodes.tolist(), nodal_outward_W=load[nodes].tolist(),
                    balance_W=float(load.sum()-extra.get("surroundings_out_W", 0.)))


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
        for key in ("escape_fractions", "emissivity_law"):
            if isinstance(spec.get(key), list):
                spec[key] = [row for row in spec[key] for _ in range(self.n**2)]
        self.inner = Cavity(self.P @ x,lambda f: (None,f),frame,refined,
                            np.repeat(eps,self.n**2),**spec)

        self.bath = self.inner.bath

    def at(self, interval):
        self.inner.at(interval)
        self.bath = self.inner.bath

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
        if self.bath is not None:
            totals.update(surroundings_K=self.bath, surroundings_out_W=fine["surroundings_out_W"])
        if "port_net_W" in fine:
            totals["port_net_W"] = fine["port_net_W"]
        if "emissivity" in fine:
            totals["subface_emissivity"] = fine["emissivity"]
        return dict(source=fine["source"],geometry=fine["geometry"],nodes=nodes.tolist(),
                    nodal_outward_W=power.tolist(), balance_W=float(power.sum()-totals.get("surroundings_out_W", 0.)),
                    subdivisions=self.n, subfaces_m=self.subfaces_m.tolist(),
                    subface_outward_W=fine["outward_W"],**totals)


def hold_ports(thermal, stage):
    """Downstream pulse clocks hold the selected preload interval's sky."""
    if not thermal.get("cavities"):
        return thermal
    walls = []
    for spec in thermal["cavities"]:
        ports = spec.get("surroundings_K")
        walls.append(dict(spec, surroundings_K=ports[stage]) if np.ndim(ports) == 2 else spec)
    return dict(thermal, cavities=walls)


def cavity(x, patch, frame, subdivisions=1, **spec):
    if type(subdivisions) is not int or subdivisions < 1:
        raise ValueError("use positive integer cavity subdivisions")
    if subdivisions == 1:
        return Cavity(x,patch,frame,**spec)
    return RefinedCavity(x,patch,frame,subdivisions=subdivisions,**spec)
