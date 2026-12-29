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
        self.normal = normals[0]
        self.initial = (positions-origin) @ self.axis
        self.previous = self.initial
        self.segment(self.previous)

    def segment(self, x):
        if x.min() < self.nodes[0] or x.max() > self.nodes[-1]:
            raise ValueError("contact outside rail, extend nodes or shorten stroke")
        return np.clip(np.searchsorted(self.nodes, x, side="right")-1, 0, len(self.nodes)-2)

    def advance(self, shift, rotation, forces, slip, work, ramp):
        travel = shift @ self.axis
        residual = shift-travel*self.axis
        if ramp is not None:
            residual -= (shift @ self.normal)*self.normal
        if np.any(rotation) or np.linalg.norm(residual) > 1e-12*np.linalg.norm(shift):
            raise ValueError("rail needs axial translation, normal motion only after first step with linear slip_rule")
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
            if ramp is not None:
                # Travel and plastic slip differ during a pressure ramp.
                # Parameter t runs from yield onset to the end of sliding.
                duration, p0, p1 = ramp
                start = x[j]+duration[j]*(self.previous[j]-x[j])
                first = p1[j]+duration[j]*(p0[j]-p1[j])
                last = p1[j]
            else:
                start = x[j]-np.sign(x[j]-self.previous[j])*slip[j]
                first = last = 1.
            if start == x[j]:
                # At fixed travel a shrinking friction cap releases energy
                # at the current material coordinate.
                heat[i:i+2] += work[j]*np.array([b-x[j], x[j]-a])/(b-a)
                continue
            # Split at every knot. Linear pressure times a linear hat is
            # quadratic on each subinterval, so two Gauss points suffice.
            lo, hi = sorted((start, x[j]))
            knots = self.nodes[(self.nodes > lo) & (self.nodes < hi)]
            t = np.sort(np.r_[0., (knots-start)/(x[j]-start), 1.])
            half = np.diff(t)/2
            for sign in (-1, 1):
                u = t[:-1]+half*(1+sign/np.sqrt(3))
                position = (1-u)*start+u*x[j]
                k = self.segment(position)
                f = (position-self.nodes[k])/(self.nodes[k+1]-self.nodes[k])
                energy = work[j]*half*((1-u)*first+u*last)/(.5*(first+last))
                np.add.at(heat, k, energy*(1-f))
                np.add.at(heat, k+1, energy*f)
        self.previous = x
        return dict(position_m=x.tolist(), segment=ids.tolist(), crossings=crossings.tolist(),
                    reaction_N=reactions.tolist(), slip_work_J=heat.tolist())
