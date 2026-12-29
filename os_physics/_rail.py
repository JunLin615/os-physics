"""One-dimensional material coordinates on a translating rigid platen."""
import numpy as np


class Rail:
    def __init__(self, positions, normals, direction, origin, nodes):
        self.axis = np.asarray(direction, float)
        origin = np.asarray(origin, float)
        self.nodes = np.asarray(nodes, float)
        if (self.axis.shape != (3,) or origin.shape != (3,) or
                not np.isfinite([self.axis, origin]).all() or
                abs(np.linalg.norm(self.axis)-1) > 1e-12 or
                np.max(abs(normals @ self.axis)) > 1e-12 or
                np.max(abs(normals-normals[0])) > 1e-12):
            raise ValueError("rail needs a unit tangent direction, xyz origin and parallel normals")
        if (self.nodes.ndim != 1 or len(self.nodes) < 2 or
                not np.isfinite(self.nodes).all() or np.any(np.diff(self.nodes) <= 0)):
            raise ValueError("rail nodes must strictly increase")
        self.initial = (positions-origin) @ self.axis
        self.previous = self.initial
        self.segment(self.previous)

    def segment(self, x):
        if x.min() < self.nodes[0] or x.max() > self.nodes[-1]:
            raise ValueError("contact outside rail, extend nodes or shorten stroke")
        return np.clip(np.searchsorted(self.nodes, x, side="right")-1, 0, len(self.nodes)-2)

    def advance(self, shift, rotation, forces, slip, work):
        travel = shift @ self.axis
        if np.any(rotation) or np.linalg.norm(shift-travel*self.axis) > 1e-12*abs(travel):
            raise ValueError("rail requires pure translation along direction")
        x = self.initial-travel
        ids = self.segment(x)
        reactions = np.zeros((len(self.nodes), 3))
        heat = np.zeros_like(self.nodes)
        crossings = abs(ids-self.segment(self.previous))
        for j, i in enumerate(ids):
            a, b = self.nodes[i:i+2]
            reactions[i:i+2] -= np.array([b-x[j], x[j]-a])[:, None]/(b-a)*forces[j]
            if work[j] == 0:
                continue
            # Constant pressure and collinear motion: slip occupies the final
            # part of the stroke, after elastic loading (also on reversal).
            start = x[j]-np.sign(x[j]-self.previous[j])*slip[j]
            lo, hi = sorted((start, x[j]))
            if hi <= lo:
                raise ValueError("rail coordinate cannot resolve slip, move origin closer")
            left = np.maximum(self.nodes[:-1], lo)
            right = np.minimum(self.nodes[1:], hi)
            length = np.maximum(right-left, 0.)
            fraction = np.clip(((left-self.nodes[:-1])+.5*length)/np.diff(self.nodes), 0., 1.)
            covered = length.sum()
            if not covered or not np.isclose(covered, slip[j], rtol=1e-8, atol=0.):
                raise ValueError("rail coordinate cannot resolve slip, move origin closer")
            energy = work[j]*(length/covered)
            heat[:-1] += energy*(1-fraction)
            heat[1:] += energy*fraction
        self.previous = x
        return dict(position_m=x.tolist(), segment=ids.tolist(), crossings=crossings.tolist(),
                    reaction_N=reactions.tolist(), slip_work_J=heat.tolist())
