"""Vertex-lumped storage for affine volumetric heat capacities."""
import numpy as np


class Law:
    def __init__(self, x, cells, ids, capacity, slope_J_m3K2, reference_K, range_K):
        c = np.asarray(capacity, float)
        s = np.asarray(slope_J_m3K2, float)
        ref = np.asarray(reference_K, float)
        bounds = np.asarray(range_K, float)
        if (s.shape != c.shape or ref.shape != c.shape or bounds.shape != (len(c), 2)
                or not all(np.isfinite(a).all() for a in (s, ref, bounds))
                or np.any(bounds[:, 0] <= 0) or np.any(bounds[:, 0] >= bounds[:, 1])
                or np.any(ref < bounds[:, 0]) or np.any(ref > bounds[:, 1])):
            raise ValueError("need capacity slope_J_m3K2 and reference_K within range_K per material")
        ends = c[:, None]+s[:, None]*(bounds-ref[:, None])
        if not np.isfinite(ends).all() or np.any(ends <= 0):
            raise ValueError("capacity must stay positive throughout range_K")
        self.cells = cells
        self.bounds = bounds[ids]
        self.ref = ref[ids]
        self.slope = s[ids]
        self.c = c[ids]
        self.weight = abs(np.linalg.det(x[cells[:, 1:]]-x[cells[:, :1]]))/24
        self.n = len(x)
        self.extra = 0.

    def check(self, temp):
        t = temp[self.cells]
        bad = np.flatnonzero((t.min(axis=1) < self.bounds[:, 0])
                             | (t.max(axis=1) > self.bounds[:, 1]))
        if len(bad):
            i = bad[0]
            raise ValueError(f"tetrahedron {i} outside capacity range_K {self.bounds[i].tolist()}")

    def at(self, temp):
        values = self.c[:, None]+self.slope[:, None]*(temp[self.cells]-self.ref[:, None])
        return self.extra + np.bincount(self.cells.ravel(), (values*self.weight[:, None]).ravel(), minlength=self.n)
