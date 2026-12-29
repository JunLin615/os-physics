"""Affine isotropic conductivity over a declared interval per material."""
import numpy as np

from . import _sparse


class Law:
    def __init__(self, cells, ids, k, blocks, slope_W_mK2, reference_K, range_K):
        slopes = np.asarray(slope_W_mK2, float)
        ref = np.asarray(reference_K, float)
        limits = np.asarray(range_K, float)
        if (slopes.shape != k.shape or ref.shape != k.shape or limits.shape != (len(k), 2)
                or not np.isfinite(limits).all() or np.any(limits[:, 0] <= 0)
                or np.any(limits[:, 0] >= limits[:, 1])
                or np.any(ref < limits[:, 0]) or np.any(ref > limits[:, 1])
                or np.any(k[:, None] + slopes[:, None]*(limits-ref[:, None]) <= 0)):
            raise ValueError("need slope_W_mK2, reference_K within range_K and positive k throughout per material")
        self.cells = cells
        ids = np.asarray(ids)
        self.ref = ref[ids]
        self.k = k[ids]
        self.ratio = slopes[ids]/self.k
        self.limits = limits[ids]
        self.blocks = np.asarray(blocks)

    def initialize(self, temp, free):
        # Adjacent materials constrain the same shared temperature.
        lower = np.zeros_like(temp)
        upper = np.full_like(temp, np.inf)
        np.maximum.at(lower, self.cells, self.limits[:, :1])
        np.minimum.at(upper, self.cells, self.limits[:, 1:])
        if np.any(lower > upper):
            raise ValueError("no common conductivity range_K at shared nodes")
        temp[free] = np.clip(temp, lower, upper)[free]

    def check(self, temp):
        values = temp[self.cells]
        bad = np.flatnonzero((values.min(axis=1) < self.limits[:, 0])
                             | (values.max(axis=1) > self.limits[:, 1]))
        if len(bad):
            i = bad[0]
            raise ValueError(f"tetrahedron {i} outside conductivity range_K {self.limits[i].tolist()}")

    def change(self, temp):
        return self.ratio*(temp[self.cells].mean(axis=1)-self.ref)

    def correction(self, temp, tangent):
        values = temp[self.cells]
        blocks = self.change(temp)[:, None, None]*self.blocks
        if tangent:
            # Each vertex changes the cell mean by one quarter of its update.
            flux = np.einsum("ijk,ik->ij", self.blocks, values)
            blocks += self.ratio[:, None, None]*flux[:, :, None]/4
        return _sparse.matrix(self.cells, blocks, len(temp))
