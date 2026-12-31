"""Incremental contact on fixed paired face quadrature in the preload frame."""

import numpy as np
from scipy.sparse import csr_matrix, eye, issparse, kron
from scipy.sparse.linalg import spsolve

from . import _sparse, surface_contact
from .frame import _array
from ._axial_ties import Ties


class Faces:
    def __init__(self, p, structure, x):
        self.share = None
        if p and "projection" in p:
            from ._follower_pulse import operators
            idx, area, normal, params, G, pos, self.share = operators(x, p)
        else:
            if not p or not p["patches"] or any(t.get("other") is None for t in p["patches"]):
                raise ValueError("preload_faces requires paired preload patches")
            idx, area, normal, params, _, G, pos, _ = surface_contact._interfaces(
                x, structure["tetrahedra"], p["patches"], True, structure["frame"])
        count = len(area)
        if not count:
            raise ValueError("no paired samples")
        self.axial = self.search = None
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
        self.ties = Ties(x, structure["tetrahedra"], p["ties"], True)
        self.tightening = p["shortening_m"]
        self.offset = np.asarray(p["displacement_m"]).ravel()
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

    def energy(self, u, q=None):
        if q is None:
            q = self.q
        # Subtract reference potential and linear work already balanced at preload.
        change = self.B @ u
        normal = .5*self.k @ (np.maximum(self.depth(u), 0.)**2 - np.minimum(self.gap, 0.)**2)
        shear = .5*(self.area/self.params[1]) @ ((q*q-self.q0*self.q0).sum(axis=1))
        bias = self.area @ ((self.move(u)*self.q0).sum(axis=1)-self.p0*change)
        if self.search:
            bias = self.search.preload @ u
            normal = .5*self.k @ np.maximum(self.depth(u), 0.)**2-self.search.reference
        return float(normal+shear+bias+(self.axial.energy(u) if self.axial else 0.))

    def report(self, u, q):
        gap = -self.depth(u)
        p = self.params[0]*np.maximum(-gap, 0.)
        h = surface_contact._conductance(self.area, self.params, p, gap)
        if self.share is not None:
            h[gap>0] = 0.
        extra = {}
        if self.axial:
            extra["axial"] = self.axial.report(u)
        if self.search:
            extra.update(target=self.search.target, source_m=self.search.positions.tolist())
            if hasattr(self.search, "geometry"):
                extra["geometry"] = self.search.geometry
        return dict(**extra, gap_m=gap.tolist(), pressure_Pa=p.tolist(), force_N=(p*self.area).tolist(),
                    conductance_W_K=h.tolist(), shear_Pa=q.tolist(), energy_J=self.energy(u, q))

    def reaction(self, p, q):
        if self.search:
            traction = p[:, None]*self.normal + q
            return self.jump.T @ (self.area[:, None]*traction).ravel()-self.search.preload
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
        if self.axial:
            K = self.axial.tangent(K, u)
        return self.add_blocks(K, jac*(self.depth(u)>0)[:, None, None])

    def envelope(self, u, q, response, T, reference):
        """Bound branch changes over a full cycle of the direct solution."""
        a = np.asarray(response["relative_real_m"]) + 1j*np.asarray(response["relative_imag_m"])
        depth = self.depth(u)
        normal = self.B @ a.ravel()
        gap_margin = abs(depth) - abs(normal)
        kn, kt, mu = self.params[:3]
        # Frobenius bound on the norm of a real tangential phasor.
        shear = kt*np.linalg.norm(self.move(a.ravel()) + normal[:, None]*self.normal, axis=1)
        friction = (depth > 0) & (mu > 0)
        margin = mu*kn*(depth-abs(normal)) - np.linalg.norm(q, axis=1) - shear
        switch = np.flatnonzero(gap_margin <= 0).tolist()
        slide = np.flatnonzero(friction & (margin <= 0)).tolist()
        self.ties.set_shortening(self.tightening)
        if self.axial:
            self.axial.update(T, reference)
        else:
            self.ties.expand(T, reference)
        extension = self.ties.B @ (self.offset + u) + self.ties.shortening
        reserve = abs(extension) - abs(self.ties.B @ a.ravel())
        ties = np.flatnonzero(reserve <= 0).tolist()
        extra = {}
        if self.axial:
            supports = self.axial.supports
            margin_support = abs(supports.depth(u))-abs(supports.B @ a.ravel())
            extra.update(support_margin_m=margin_support.tolist(),
                         support_switch=np.flatnonzero(margin_support <= 0).tolist())
            if self.ties.guides:
                margins = [abs(g.report(self.offset+u)["margin_m"])-np.linalg.norm(g.G @ a.ravel())
                           for g in self.ties.guides.values()]
                extra.update(guide_margin_m=np.asarray(margins).tolist(),
                             guide_switch=[i for i, v in zip(self.ties.guides, margins) if v <= 0])
        return dict(**extra, tie_margin_m=reserve.tolist(), tie_switch=ties, gap_margin_m=gap_margin.tolist(), contact_switch=switch,
                    friction_samples=np.flatnonzero(friction).tolist(),
                    friction_margin_Pa=margin[friction].tolist(), friction_limit=slide,
                    within=not (switch or slide or ties or extra.get("support_switch") or extra.get("guide_switch")))

    def equilibrium(self, K, target, free, u):
        """One quasi-static increment from accepted anchors, with frozen heat."""
        grid = np.ix_(free, free)
        displacement = u.copy()
        for iteration in range(41):
            p, q, jac, state, _, _ = self.trial(displacement, u, self.q)
            contact = self.reaction(p, q)
            if self.axial:
                contact += self.axial.reaction(displacement)
            internal = K @ displacement
            residual = target + contact - internal
            error = np.linalg.norm(residual[free])
            scale = sum(np.linalg.norm(f[free]) for f in (target, contact, internal))
            if error <= 1e-10*scale:
                record = self.report(displacement, q)
                record.update(state=state.tolist(), residual_N=float(error), iterations=iteration)
                return displacement, record
            # At exactly zero tangential trial the general return map takes
            # its stick derivative even for mu=0. These faces are frictionless.
            mask = (self.params[2] == 0) & (p > 0)
            n = self.normal[mask]
            jac[mask] = self.params[0, mask, None, None]*n[:, :, None]*n[:, None, :]
            base = self.axial.tangent(K, displacement) if self.axial else K
            tangent = self.add_blocks(base, jac)[grid]
            solve = spsolve if issparse(K) else np.linalg.solve
            step = solve(tangent, residual[free])
            for halve in range(16):
                candidate = displacement.copy()
                candidate[free] += step / (2**halve)
                pressure, shear = self.trial(candidate, u, self.q)[:2]
                imbalance = target + self.reaction(pressure, shear) - K @ candidate
                if self.axial:
                    imbalance += self.axial.reaction(candidate)
                if np.linalg.norm(imbalance[free]) < error:
                    displacement = candidate
                    break
            else:
                break
        raise ValueError("unresolved static face balance, check constraints and load increment")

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
            if self.axial:
                reaction, derivative, active, loads = self.axial.interval(u, end)
                radial, base = self.axial.guide_interval(u, end, A, dt**2/2)
                force += dt/2*(reaction+radial)
            residual = rhs - A @ mid + force
            scale = np.linalg.norm(rhs[free]) + np.linalg.norm(force[free])
            if np.linalg.norm(residual[free]) <= 1e-10*scale:
                break
            slope = .5*np.where(hit, np.where(start>0, f*f, 1-f*f), closed)
            jac += (kn*(slope-(gap<0)))[:, None, None]*nn
            if not self.axial:
                base = A
            else:
                base = self.axial.supports.add(base, self.axial.B, (dt**2/2)*derivative)
            tangent = self.add_blocks(base, (dt**2/2)*jac)[grid]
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
        if self.share is not None:
            heat = self.G.maximum(0).T @ (self.share*slip) - self.G.minimum(0).T @ ((1-self.share)*slip)
            # Only the pressure-independent term needs a time fraction.
            # Mean pressure already includes the open interval.
            h = self.area*(self.params[5]*np.where((start==0)&(gap==0),1.,closed)
                           + self.params[6]*mean)
        details = dict(
            patch=self.index.tolist(), area_m2=self.area.tolist(), positions_m=self.pos.tolist(),
            normal=self.normal.tolist(), state=state.tolist(), changed=np.flatnonzero(hit).tolist(),
            closed_fraction=closed.tolist(), mean_conductance_W_K=h.tolist(),
            normal_impulse_N_s=(dt*self.area*mean).tolist(),
            shear_impulse_N_s=(dt*self.area[:, None]*q).tolist(),
            normal_work_J=(-self.area*mean*(self.B @ (dt*mid))).tolist(),
            shear_work_J=(self.area*(travel*q).sum(axis=1)).tolist(),
            slip_J=slip.tolist(), shear_discretization_J=numerical.tolist())
        if self.axial:
            details.update(active_fraction=active.tolist(), axial_impulse_N_s=(dt*loads).tolist())
        return mid, h, heat, numerical.sum(), details
