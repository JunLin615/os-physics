"""Beer absorption and consistent P1 heat loads on deformed tetrahedra."""
import math
import numpy as np


class Bulk:
    def __init__(self, laws, volume, frame):
        if not isinstance(volume, dict) or volume.get("frame") != frame:
            raise ValueError("supply the deformed volume in the scene frame")
        nodes = np.asarray(volume["nodes_m"], float)
        cells = np.asarray(volume["tetrahedra"])
        names = volume["cell_bodies"]
        if (nodes.ndim != 2 or nodes.shape[1] != 3 or not np.isfinite(nodes).all()
                or cells.shape != (len(names), 4) or cells.dtype.kind not in "iu"
                or np.any(cells < 0) or np.any(cells >= len(nodes))):
            raise ValueError("use finite xyz points and four node indices per named cell")
        if not isinstance(laws, dict) or not laws or not laws.keys() <= set(names):
            raise ValueError("give bulk absorption for named bodies")
        for law in laws.values():
            if (not isinstance(law, dict) or set(law) != {"source", "absorption_per_m"}
                    or not isinstance(law["source"], str) or not law["source"].strip()
                    or type(law["absorption_per_m"]) not in (int, float)
                    or not 0 <= law["absorption_per_m"] < np.inf):
                raise ValueError("give bulk source and nonnegative finite power absorption_per_m")
        self.original = [k for k, name in enumerate(names) if name in laws]
        self.bodies = [names[k] for k in self.original]
        self.laws = laws
        self.cells = cells[self.original]
        x = nodes[self.cells]
        self.base = x[:, 0]
        try:
            inv = np.linalg.inv((x[:, 1:]-x[:, :1]).transpose(0, 2, 1))
        except np.linalg.LinAlgError as exc:
            raise ValueError("degenerate deformed bulk tetrahedron") from exc
        self.grad = np.concatenate((-inv.sum(axis=1, keepdims=True), inv), axis=1)
        self.power = np.zeros(len(nodes))
        self.segments = []
        self.legs = 0

    def propagate(self, origin, direction, length, watts, ray, route, tolerance_m):
        self.legs += 1
        # Clip the launch interval against all four barycentric half spaces.
        at = (self.grad @ (origin-self.base)[..., None])[..., 0]
        at[:, 0] += 1.
        rate = self.grad @ direction
        parallel = abs(rate) <= 1e-14*np.linalg.norm(self.grad, axis=2)
        cross = np.divide(-at, rate, out=np.zeros_like(rate), where=~parallel)
        lo = np.maximum(0., np.where((rate > 0) & ~parallel, cross, -np.inf).max(axis=1))
        hi = np.minimum(length, np.where((rate < 0) & ~parallel, cross, np.inf).min(axis=1))
        valid = (hi > lo) & ~np.any(parallel & (at < -1e-12), axis=1)
        end = 0.
        previous = None
        for k in sorted(np.flatnonzero(valid), key=lo.__getitem__):
            start = max(end, float(lo[k]))
            body = self.bodies[k]
            if min(end, hi[k])-lo[k] > tolerance_m:
                # Along a shared face/edge both cells have identical P1 restriction.
                shared = set(self.cells[k]) & set(self.cells[previous])
                middle = at[k]+rate[k]*(lo[k]+min(end, hi[k]))/2
                if body != self.bodies[previous] or any(
                        w > 1e-10 and node not in shared for w, node in zip(middle, self.cells[k])):
                    raise ValueError("overlapping absorbing tetrahedra on ray")
            if hi[k] <= start:
                continue
            end = float(hi[k])
            previous = k
            distance = end-start
            tau = self.laws[body]["absorption_per_m"]*distance
            lost = watts*(-math.expm1(-tau))
            # Normalized first moment of exp(-tau*x) over the unit segment.
            mean = (.5-tau/12+tau**3/720 if tau < .001 else
                    1/tau-(1/math.expm1(tau) if tau < 700 else 0.))
            p1 = np.maximum(0., at[k]+rate[k]*(start+distance*mean))
            self.power[self.cells[k]] += lost*p1/p1.sum()
            self.segments.append(dict(ray=ray, route=route, body=body, cell=self.original[k],
                                      start_m=start, length_m=distance, incident_W=watts, absorbed_W=lost))
            watts *= math.exp(-tau)
        return watts

    def audit(self):
        return dict(bulk_absorbed_W=float(self.power.sum()), bulk_nodal_W=self.power.tolist(),
                    bulk_segments=self.segments, bulk_cell_tests=self.legs*len(self.cells))
