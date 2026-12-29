"""Integrate affine heat flux on plane cuts of a tetrahedral mesh."""
from itertools import combinations

import numpy as np


def _positive(values):
    """Mean positive part of an affine scalar over each triangle."""
    low, mid, high = np.sort(values,axis=1).T
    result = np.maximum(values.mean(axis=1),0.)
    # The triangle at the isolated sign has area fraction equal to
    # the product of the two edge fractions, and mean tip value / 3.
    pos = (low < 0) & (mid <= 0) & (high > 0)
    neg = (low < 0) & (mid > 0) & (high > 0)
    a,b,c = low[pos], mid[pos], high[pos]
    result[pos] = c/3*(c/(c-a))*(c/(c-b))
    a,b,c = low[neg], mid[neg], high[neg]
    result[neg] = (a+b+c)/3 - a/3*(a/(a-b))*(a/(a-c))
    return result


class PlaneCut:
    label = "force section"

    def __init__(self, x, cells, *, origin_m, normal, side, tolerance_m=0.):
        origin, vector = np.asarray(origin_m,float), np.asarray(normal,float)
        magnitude = np.linalg.norm(vector)
        if (origin.shape != (3,) or vector.shape != (3,) or not 0 < magnitude < np.inf
                or not np.isfinite(origin).all() or not 0 <= tolerance_m < np.inf
                or side not in ("minus","plus")):
            raise ValueError(f"{self.label} needs xyz origin_m, nonzero normal, minus/plus side and nonnegative tolerance_m")
        self.origin = origin
        self.tolerance = tolerance_m
        self.normal = vector/magnitude
        self.side = side
        distance = self.distances(x)
        # Move the cut infinitesimally toward the selected trace.
        self.minus = distance <= 0 if side == "plus" else distance < 0
        signed = distance[cells]
        if np.any(np.all(signed == 0, axis=1)):
            raise ValueError(f"{self.label} tolerance_m spans an entire cell")
        candidates = np.flatnonzero((signed.min(axis=1)<=0) & (signed.max(axis=1)>=0))
        triangles, ids = [], []
        vertices = np.eye(4)
        for i in candidates:
            d = signed[i]
            points = list(vertices[d==0])
            if len(points)==3 and np.any(d>0) != (side=="plus"):
                continue
            for a,b in combinations(range(4),2):
                if d[a]*d[b] < 0:
                    points.append((d[b]*vertices[a]-d[a]*vertices[b])/(d[b]-d[a]))
            if len(points)<3:
                continue
            points = np.asarray(points)
            if len(points)==4:
                xyz = points @ x[cells[i]]
                v = xyz-xyz.mean(axis=0)
                order = np.argsort(np.arctan2(v @ np.cross(self.normal,v[0]), v @ v[0]))
                points = points[order]
                triangles.append(points[[0,2,3]])
                ids.append(i)
            triangles.append(points[:3])
            ids.append(i)
        if not ids:
            raise ValueError(f"no {self.label} area, check plane position and side")
        self.ids = np.array(ids)
        self.weights = np.array(triangles)
        self.nodes = cells[self.ids]
        a,b,c = (self.weights @ x[self.nodes]).transpose(1,0,2)
        self.areas = abs(np.cross(b-a,c-a) @ self.normal)/2

    def distances(self,x):
        distance = (x-self.origin) @ self.normal
        distance[np.abs(distance) <= self.tolerance] = 0.
        return distance


class Section(PlaneCut):
    label = "heat section"

    def report(self, temp, flux, derivative, conductive_load):
        normal_flux = np.asarray(flux)[self.ids] @ self.normal
        values = np.repeat(normal_flux[:,None],3,axis=1)
        if derivative is not None:
            temperatures = temp[self.nodes]
            deviation = temperatures-temperatures.mean(axis=1,keepdims=True)
            values += ((derivative[self.ids] @ self.normal)[:,None]
                       * np.einsum("ijk,ik->ij",self.weights,deviation))
        nodal = float(conductive_load[self.minus].sum())
        net = float(self.areas @ values.mean(axis=1))
        return dict(side=self.side, normal=self.normal.tolist(), cells=len(np.unique(self.ids)),
                    nodal_cut_W=nodal, section_minus_nodal_W=net-nodal,
                    area_m2=float(self.areas.sum()), net_W=net,
                    forward_W=float(self.areas @ _positive(values)),
                    reverse_W=float(self.areas @ _positive(-values)))
