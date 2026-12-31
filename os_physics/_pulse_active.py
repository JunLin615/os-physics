"""Evolving axial bearings, supplemental unilateral supports and face traces."""

import numpy as np
from scipy.sparse import csr_matrix, eye, kron, vstack


class Axial:
    """Ties and supports share positive-part potentials in increment coordinates."""

    def __init__(self, faces, supports, temperature, reference):
        self.ties, self.supports = faces.ties, supports
        self.tightening = faces.tightening
        self.offset = self.ties.B @ faces.offset
        self.B = vstack([self.ties.B, supports.B], format="csr")
        self.k = np.r_[self.ties.k, supports.k]
        self.update(temperature, reference)
        self.bias = self.k*np.maximum(self.base, 0.)
        self.bias[len(self.ties.k):] = 0.
        self.initial = .5*self.bias @ np.maximum(self.base, 0.)

    def update(self, temperature, reference):
        self.ties.set_shortening(self.tightening)
        self.ties.expand(temperature, reference)
        self.base = np.r_[self.offset+self.ties.shortening, -self.supports.gap]

    def depth(self, u):
        return self.base+self.B @ u

    def energy(self, u):
        d = np.maximum(self.depth(u), 0.)
        return float(.5*self.k @ d**2-self.initial-self.bias @ (self.B @ u))

    def report(self, u):
        n = len(self.ties.k)
        d = self.depth(u)
        return dict(extension_m=d[:n].tolist(),
                    tension_N=(self.k[:n]*np.maximum(d[:n], 0.)).tolist(),
                    supports=self.supports.report(u), energy_J=self.energy(u))

    def reaction(self, u):
        return self.B.T @ (self.bias-self.k*np.maximum(self.depth(u), 0.))

    def tangent(self, A, u):
        return self.supports.add(A, self.B, self.k*(self.depth(u)>0))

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
