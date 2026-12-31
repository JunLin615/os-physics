"""Evolving axial bearings, supplemental unilateral supports and face traces."""

import numpy as np
from scipy.sparse import csr_matrix, eye, issparse, kron, vstack


class Axial:
    """Ties and supports share positive-part potentials in increment coordinates."""

    def __init__(self, faces, supports, temperature, reference):
        self.ties, self.supports = faces.ties, supports
        self.tightening = faces.tightening
        self.origin = faces.offset
        self.offset = self.ties.B @ faces.offset
        self.B = vstack([self.ties.B, supports.B], format="csr")
        self.k = np.r_[self.ties.k, supports.k]
        self.update(temperature, reference)
        self.bias = self.k*np.maximum(self.base, 0.)
        self.bias[len(self.ties.k):] = 0.
        self.initial = .5*self.bias @ np.maximum(self.base, 0.)

    def update(self, temperature, reference):
        self.ties.set_shortening(self.tightening)
        core = {i: value-reference for i, (_, _, _, value) in self.ties.cores.items()}
        self.ties.expand(temperature, reference, core_delta=core)
        self.base = np.r_[self.offset+self.ties.shortening, -self.supports.gap]

    def depth(self, u):
        return self.base+self.B @ u

    def energy(self, u):
        d = np.maximum(self.depth(u), 0.)
        energy = .5*self.k @ d**2-self.initial-self.bias @ (self.B @ u)
        for g in self.ties.guides.values():
            energy += (g.report(self.origin+u)["energy_J"]-g.report(self.origin)["energy_J"]
                       -g.force(self.origin) @ (g.G @ u))
        return float(energy)

    def report(self, u):
        n = len(self.ties.k)
        d = self.depth(u)
        extra = {}
        if self.ties.guides:
            extra["guides"] = [dict(tie=i, **g.report(self.origin+u))
                               for i, g in self.ties.guides.items()]
        if self.ties.cores:
            extra["cores"] = self.cores()
        return dict(**extra, extension_m=d[:n].tolist(),
                    tension_N=(self.k[:n]*np.maximum(d[:n], 0.)).tolist(),
                    supports=self.supports.report(u), energy_J=self.energy(u))

    def cores(self):
        return [dict(tie=i, core_K=float(v)) for i, (_, _, _, v) in self.ties.cores.items()]

    def reaction(self, u):
        return (self.B.T @ (self.bias-self.k*np.maximum(self.depth(u), 0.))
                +self.ties.radial(self.origin)-self.ties.radial(self.origin+u))

    def tangent(self, A, u):
        for g in self.ties.guides.values():
            matrix = g.tangent(self.origin+u)
            A = A + (matrix if issparse(A) else matrix.toarray())
        return self.supports.add(A, self.B, self.k*(self.depth(u)>0))

    def guide_interval(self, start, end, A, scale):
        # Secant in squared radius, times r0+r1. Work is exactly the
        # difference of the two radial positive-part potentials.
        force = np.zeros_like(start)
        for g in self.ties.guides.values():
            r, s = g.G @ (self.origin+start), g.G @ (self.origin+end)
            a, b, gap = np.linalg.norm(r), np.linalg.norm(s), g.gap
            if max(a, b) <= gap:
                coef = slope = 0.
            elif min(a, b) >= gap:
                coef = .5*g.k*(1-2*gap/(a+b))
                slope = g.k*gap/(a+b)**2
            else:
                coef = .5*g.k*(max(a,b)-gap)**2/(abs(b-a)*(a+b))
                slope = (g.k*max(b-gap, 0.)-2*b*coef)/((b-a)*(a+b))
            force += g.G.T @ (g.force(self.origin)-coef*(r+s))
            jac = coef*np.eye(3)
            if b:
                jac += slope*np.outer(r+s, s/b)
            matrix = g.G.T @ csr_matrix(scale*jac) @ g.G
            A = A + (matrix if issparse(A) else matrix.toarray())
        return force, A

    def interval(self, start, end):
        a, b = self.depth(start), self.depth(end)
        hit = (a > 0) != (b > 0)
        f = np.divide(a, a-b, where=hit, out=np.zeros_like(a))
        active = np.where(hit, np.where(a>0, f, 1-f), (b>0).astype(float))
        mean = .5*self.k*active*(np.maximum(a, 0.)+np.maximum(b, 0.))
        slope = .5*self.k*np.where(hit, np.where(a>0, f*f, 1-f*f), active)
        return self.B.T @ (self.bias-mean), slope, active, mean


class Search:
    """Cast first-side material points onto displaced target triangles."""

    def __init__(self, faces, patches, x):
        self.patches = patches
        self.x = x
        self.first = faces.G.maximum(0.).tocsr()
        self.original = faces.G
        self.gap = faces.gap.copy()
        self.preload = faces.jump.T @ (faces.area[:, None]*(
            faces.normal*faces.p0[:, None]+faces.q0)).ravel()
        self.trace = csr_matrix((-faces.normal.ravel(), np.arange(3*len(faces.area)),
                                 3*np.arange(len(faces.area)+1)),
                                shape=(len(faces.area), 3*len(faces.area)))
        self.reference = .5*faces.k @ np.minimum(faces.gap, 0.)**2
        self.heat = faces.params[5:8].copy()

    def map(self, faces, u):
        current = self.x+(faces.offset+u).reshape(self.x.shape)
        positions = self.first @ current
        G = self.first.tolil()
        target = []
        for i, (p, n, patch) in enumerate(zip(positions, faces.normal, faces.index)):
            best = None
            for j, nodes in enumerate(self.patches[patch]["other"]):
                a, b, c = current[nodes]
                try:
                    r, s, z = np.linalg.solve(np.column_stack((b-a, c-a, n)), p-a)
                except np.linalg.LinAlgError as exc:
                    raise ValueError("singular target projection, refine deformation") from exc
                weights = np.array([1-r-s, r, s])
                if min(weights) < -1e-12:
                    continue
                weights = np.maximum(weights, 0.)
                if best is None or abs(z) < best[0]:
                    best = abs(z), j, nodes, weights/weights.sum()
            if best is None:
                target.append(None)
                G[i, :] = 0.
            else:
                _, j, nodes, weights = best
                target.append(j)
                G[i, nodes] = -weights
        faces.G = G.tocsr()
        faces.jump = kron(faces.G, eye(3), format="csr")
        faces.B = self.trace @ faces.jump
        # Preserve the preload gap datum while changing the opposing material.
        delta = (faces.G-self.original) @ (self.x+faces.offset.reshape(self.x.shape))
        faces.gap = self.gap + (delta*faces.normal).sum(axis=1)
        missing = np.array([j is None for j in target])
        faces.gap[missing] = 0.
        faces.local[3] = faces.gap
        faces.params[5:8] = self.heat*(~missing)
        self.positions, self.target = positions, target
