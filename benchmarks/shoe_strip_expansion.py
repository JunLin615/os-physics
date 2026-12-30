"""Thermal moments on each counterface tetrahedron for a thin P1 sheet."""
import numpy as np

from .platen_feedback import _plate


class Sheet:
    def __init__(self, x, cells, records, n, alpha):
        if (type(n) is not int or n < 1 or not np.isfinite(alpha)
                or len(np.unique(x[:, 1:], axis=0)) != 4):
            raise ValueError("use one lateral brick, positive sheet divisions and finite alpha")
        self.n = n
        self.alpha = alpha
        y, faces, _, _ = _plate(n)
        # Three degree-two points on each sheet triangle.
        rule = np.eye(3)*.5+1/6
        yz = (rule @ y[faces]).reshape(-1, 2)
        ones = np.ones(len(yz))
        self.q = np.column_stack([yz, ones])
        self.faces = faces
        self.rule = rule
        self.records = records
        self.strain = np.array([alpha]*3+[0.]*3)
        self.cell_means = None
        self.weights = []
        for tet in x[np.asarray(cells)]:
            p, counts = np.unique(tet[:, 1:], axis=0, return_counts=True)
            # Local thickness / layer thickness is the barycentric coordinate
            # of the corner shared by the two vertices at different x.
            bary = self.q @ np.linalg.inv(np.column_stack([p, np.ones(3)]))
            w = np.where(bary.min(axis=1) >= 0., bary[:, counts.argmax()], 0.)
            self.weights.append(w*6/len(yz))  # integral divided by tet volume

    def loads(self, rise, u):
        rise = np.asarray(rise)
        if rise.shape != ((self.n+1)**2,) or not np.isfinite(rise).all():
            raise ValueError("one finite rise per sheet node required")
        self.cell_means = None
        self.temperature = (rise[self.faces] @ self.rule.T).ravel()
        load = np.zeros(u.size)
        for (ids, B, D, _, volume), w in zip(self.records, self.weights):
            load[ids] += volume*(B.T @ D @ self.strain)*(w @ self.temperature)
        return load

    def cell_loads(self, means, u):
        self.cell_means = np.asarray(means)
        load = np.zeros(u.size)
        for (ids, B, D, _, V), mean in zip(self.records, self.cell_means, strict=True):
            load[ids] += V*(B.T @ D @ self.strain)*mean
        return load

    def energy(self, u):
        if self.cell_means is not None:
            total = 0.
            for (ids, B, D, _, V), mean in zip(self.records, self.cell_means, strict=True):
                d = B @ u.ravel()[ids]-mean*self.strain
                total += .5*V*(d @ D @ d)
            return float(total)
        total = 0.
        for (ids, B, D, _, volume), w in zip(self.records, self.weights):
            strain = B @ u.ravel()[ids]-self.temperature[:, None]*self.strain
            total += .5*volume*(w @ ((strain @ D)*strain).sum(axis=1))
        return float(total)


if __name__ == "__main__":
    import json
    from .shoe_strip_compliance import compare
    for alpha in (0., 1e-6, 1e-5):
        print(json.dumps(compare(alpha_per_K=alpha), allow_nan=False), flush=True)
