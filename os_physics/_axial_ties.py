"""Small-motion tension-only links with distributed bearing on tagged faces."""
from itertools import combinations

import numpy as np
from scipy.sparse import coo_matrix, diags


class Ties:
    def __init__(self, x, cells, ties):
        exterior = {}
        for cell in cells:
            for face in combinations(sorted(cell), 3):
                exterior[face] = exterior.get(face, 0)+1

        def bearing(faces):
            seen = set()
            for face in faces:
                key = tuple(sorted(face))
                if (key in seen or exterior.get(key) != 1
                        or any(type(i) is not int for i in face)):
                    raise ValueError("use distinct exterior triangles per tie bearing")
                seen.add(key)
            if not seen:
                raise ValueError("empty tie bearing")
            ids = np.asarray(faces)
            a, b, c = x[ids].transpose(1, 0, 2)
            area = np.linalg.norm(np.cross(b-a, c-a), axis=1)/2
            weights = np.repeat(area/(3*area.sum()), 3)
            return ids.ravel(), weights, weights @ x[ids.ravel()]

        self.centers = []
        self.k = []
        self.axis = []
        rows, cols, values = [], [], []
        for i, tie in enumerate(ties):
            if set(tie) != {"a", "b", "stiffness_N_m"}:
                raise ValueError("tie requires a, b and stiffness_N_m")
            k = tie["stiffness_N_m"]
            if type(k) not in (int,float) or not 0 < k < np.inf:
                raise ValueError("positive finite tie stiffness_N_m required")
            left, right = bearing(tie["a"]), bearing(tie["b"])
            delta = right[2]-left[2]
            length = np.linalg.norm(delta)
            if set(left[0]) & set(right[0]) or not 0 < length < np.inf:
                raise ValueError("tie needs disjoint bearings and distinct centroids")
            axis = delta/length
            self.centers.append([left[2].tolist(), right[2].tolist()])
            self.axis.append(axis)
            self.k.append(k)
            for sign, (ids, w, _) in ((-1, left), (1, right)):
                rows.extend([i]*(3*len(ids)))
                cols.extend((3*ids[:, None]+np.arange(3)).ravel())
                values.extend(np.outer(w, sign*axis).ravel())
        self.k = np.array(self.k)
        self.B = coo_matrix((values, (rows, cols)), shape=(len(ties), x.size)).tocsr()
        self.B.eliminate_zeros()

    def set_shortening(self, values):
        a = np.asarray(values)
        if a.shape != self.k.shape or a.dtype.kind not in "iuf" or not np.isfinite(a).all():
            raise ValueError("give one finite shortening_m per tie, positive tightens")
        self.shortening = a

    def force(self, u):
        return self.k*np.maximum(self.B @ u+self.shortening, 0.)

    def tangent(self, u):
        return self.B.T @ diags(self.k*((self.B @ u+self.shortening) > 0)) @ self.B

    def report(self, u):
        return [dict(centroids_m=self.centers[i], axis=self.axis[i].tolist(),
                     separation_change_m=float(delta), tension_N=float(force),
                     force_on_a_N=(force*self.axis[i]).tolist(),
                     energy_J=float(.5*force**2/self.k[i]))
                for i, (delta, force) in enumerate(zip(self.B @ u, self.force(u)))]
