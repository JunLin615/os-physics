"""Small-motion circular clearance at the free end of a guided shank."""
import numpy as np
from scipy.sparse import coo_matrix, csr_matrix


def _cross(r):
    x, y, z = r
    return np.array([[0., -z, y], [z, 0., -x], [-y, x, 0.]])


class Guide:
    def __init__(self, x, left, right, *, clearance_m, stiffness_N_m):
        if any(type(v) not in (float, int) or not 0 < v < np.inf
               for v in (clearance_m, stiffness_N_m)):
            raise ValueError("require positive finite radial clearance_m and stiffness_N_m")
        self.gap = clearance_m
        self.k = stiffness_N_m
        delta = right[2]-left[2]
        axis = delta/np.linalg.norm(delta)
        plane = np.eye(3)-np.outer(axis, axis)
        # Best infinitesimal rotation at a. Transport a's motion to b.
        offsets = [_cross(r) for r in x[left[0]]-left[2]]
        inertia = sum(w*(R.T @ R) for w, R in zip(left[1], offsets))
        lever = _cross(delta) @ np.linalg.inv(inertia)
        a = [w*plane @ (lever @ R-np.eye(3)) for w, R in zip(left[1], offsets)]
        b = [w*plane for w in right[1]]
        ids = (3*np.r_[left[0], right[0]][:, None]+np.arange(3)).ravel()
        self.G = coo_matrix((np.hstack(a+b).ravel(),
                             (np.repeat(np.arange(3), len(ids)), np.tile(ids, 3))),
                            shape=(3, x.size)).tocsr()

    def force(self, u):
        r = self.G @ u
        d = np.linalg.norm(r)
        return self.k*(1-self.gap/d)*r if d > self.gap else np.zeros(3)

    def tangent(self, u):
        r = self.G @ u
        d = np.linalg.norm(r)
        if d <= self.gap:
            return csr_matrix((u.size, u.size))
        ratio = self.gap/d
        D = self.k*((1-ratio)*np.eye(3)+ratio*np.outer(r/d, r/d))
        return self.G.T @ csr_matrix(D) @ self.G

    def report(self, u):
        r = self.G @ u
        f = self.force(u)
        return dict(offset_m=r.tolist(), margin_m=float(self.gap-np.linalg.norm(r)),
                    force_on_a_N=f.tolist(), energy_J=float(f @ f/(2*self.k)))
