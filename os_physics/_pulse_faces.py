"""Incremental contact on fixed paired face quadrature in the preload frame."""

import numpy as np
from scipy.sparse import csr_matrix, eye, issparse, kron
from scipy.sparse.linalg import spsolve

from . import _sparse, surface_contact
from .frame import _array


class Faces:
    def __init__(self, p, structure, x):
        if not p or not p["patches"] or any(t.get("other") is None for t in p["patches"]):
            raise ValueError("preload_faces requires paired preload patches")
        idx, area, normal, params, _, G, pos, _ = surface_contact._interfaces(
            x, structure["tetrahedra"], p["patches"], True, structure["frame"])
        count = len(area)
        if not count:
            raise ValueError("no paired samples")
        self.index, self.area, self.normal, self.params, self.G, self.pos = (
            idx, area, normal, params, G, pos)
        self.jump = kron(G, eye(3), format="csr")
        trace = csr_matrix((-normal.ravel(), np.arange(3*count), 3*np.arange(count+1)),
                           shape=(count, 3*count))
        self.B = trace @ self.jump
        self.k = params[0]*area
        self.gap = _array(p["effective_gap_m"], (count,), "effective_gap_m")
        self.q0 = _array(p["shear_Pa"], (count, 3), "shear_Pa")
        self.p0 = _array(p["pressure_Pa"], (count,), "pressure_Pa")
        if (not np.allclose(self.p0, params[0]*np.maximum(-self.gap, 0.), atol=1e-9, rtol=1e-10)
                or np.any(np.linalg.norm(self.q0, axis=1) > params[2]*self.p0*(1+1e-10))):
            raise ValueError("inconsistent preload contact")
        self.local = params.copy()
        self.local[4] = 0.
        self.local[3] = self.gap

    def depth(self, u):
        return self.B @ u - self.gap

    def move(self, u):
        return (self.jump @ u).reshape(-1, 3)

    def trial(self, u, previous, q):
        # Set tangential anchor from the incoming elastic shear.
        anchors = self.move(previous) + q/self.params[1, :, None]
        anchors -= (anchors*self.normal).sum(axis=1)[:, None]*self.normal
        return surface_contact._law(self.move(u), anchors, self.normal, self.local)

    def energy(self, u):
        q = self.q
        # Subtract reference potential and linear work already balanced at preload.
        change = self.B @ u
        normal = .5*self.k @ (np.maximum(self.depth(u), 0.)**2 - np.minimum(self.gap, 0.)**2)
        shear = .5*(self.area/self.params[1]) @ ((q*q-self.q0*self.q0).sum(axis=1))
        bias = self.area @ ((self.move(u)*self.q0).sum(axis=1)-self.p0*change)
        return float(normal+shear+bias)

    def report(self, u, q):
        gap = -self.depth(u)
        p = self.params[0]*np.maximum(-gap, 0.)
        h = surface_contact._conductance(self.area, self.params, p, gap)
        return dict(gap_m=gap.tolist(), pressure_Pa=p.tolist(), force_N=(p*self.area).tolist(),
                    conductance_W_K=h.tolist(), shear_Pa=q.tolist(), energy_J=self.energy(u))

    def reaction(self, p, q):
        traction = (p-self.p0)[:, None]*self.normal + q-self.q0
        return self.jump.T @ (self.area[:, None]*traction).ravel()

    def add_blocks(self, A, jac):
        ids = np.arange(self.jump.shape[0]).reshape(-1, 3)
        local = _sparse.matrix(ids, self.area[:, None, None]*jac, self.jump.shape[0])
        term = self.jump.T @ local @ self.jump
        return A + (term if issparse(A) else term.toarray())

    def tangent(self, K, u):
        # Hypothetical sticking spectrum. Transient steps use the return map.
        nn = self.normal[:, :, None]*self.normal[:, None, :]
        kn, kt, mu = self.params[:3]
        jac = kn[:, None, None]*nn + (kt*(mu > 0))[:, None, None]*(np.eye(3)-nn)
        return self.add_blocks(K, jac*(self.depth(u)>0)[:, None, None])

    def advance(self, A, rhs, free, u, dt):
        """Discrete normal gradient and implicit endpoint Coulomb return."""
        start = self.depth(u)
        grid = np.ix_(free, free)
        mid = np.zeros_like(u)
        nn = self.normal[:, :, None]*self.normal[:, None, :]
        kn, kt = self.params[:2]
        for _ in range(40):
            end = u + dt*mid
            p, q, jac, state, _, gap = self.trial(end, u, self.q)
            hit = (start > 0) != (gap < 0)
            f = np.divide(start, start+gap, where=hit, out=np.zeros_like(start))
            closed = np.where(hit, np.where(start>0, f, 1-f), (gap<0).astype(float))
            mean = .5*closed*(kn*np.maximum(start, 0.)+p)
            force = dt/2*self.reaction(mean, q)
            residual = rhs - A @ mid + force
            scale = np.linalg.norm(rhs[free]) + np.linalg.norm(force[free])
            if np.linalg.norm(residual[free]) <= 1e-10*scale:
                break
            slope = .5*np.where(hit, np.where(start>0, f*f, 1-f*f), closed)
            jac += (kn*(slope-(gap<0)))[:, None, None]*nn
            tangent = self.add_blocks(A, (dt**2/2)*jac)[grid]
            solve = spsolve if issparse(A) else np.linalg.solve
            mid[free] += solve(tangent, residual[free])
        else:
            raise ValueError("unresolved paired contact, reduce dt_s or check constraints")

        # Backward Euler shear work splits into recoverable energy, sliding
        # dissipation and a nonnegative temporal discretization loss.
        dq = q-self.q
        travel = self.move(dt*mid)
        plastic = travel + dq/kt[:, None]
        slip = np.where(state=="slip", np.maximum(0., -(plastic*q).sum(axis=1)), 0.)*self.area
        numerical = .5*self.area/kt*(dq*dq).sum(axis=1)
        heat = abs(self.G).T @ (.5*slip)
        self.q = q
        h = surface_contact._conductance(self.area, self.params, mean, gap)
        details = dict(
            patch=self.index.tolist(), area_m2=self.area.tolist(), positions_m=self.pos.tolist(),
            normal=self.normal.tolist(), state=state.tolist(), changed=np.flatnonzero(hit).tolist(),
            closed_fraction=closed.tolist(), mean_conductance_W_K=h.tolist(),
            normal_impulse_N_s=(dt*self.area*mean).tolist(),
            shear_impulse_N_s=(dt*self.area[:, None]*q).tolist(),
            normal_work_J=(-self.area*mean*(self.B @ (dt*mid))).tolist(),
            shear_work_J=(self.area*(travel*q).sum(axis=1)).tolist(),
            slip_J=slip.tolist(), shear_discretization_J=numerical.tolist())
        return mid, h, heat, numerical.sum(), details
