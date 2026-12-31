"""P1 and quadratic index gradients in deformed cells with parallel transport of polarization."""
from collections import defaultdict

import numpy as np
from scipy.integrate import solve_ivp


class Medium:
    def __init__(self, case, motion, nodes, index, faces, law, quadratic=False):
        self.quadratic = None
        if quadratic:
            from ._lens_quadratic import Fields
            self.quadratic = Fields(case, motion, index, law, faces)
        self.nodes = nodes
        self.cells = np.asarray(case["tetrahedra"])
        self.n = index+law.get("dn_per_K", 0.)*np.asarray(case["delta_K"])
        if self.n.shape != (len(nodes),) or not np.all(self.n > 0):
            raise ValueError("need positive refractive indices at all vertices")
        self.boundary = {face: i for i, face in enumerate(faces)}
        self.adjacent = defaultdict(list)
        for i, cell in enumerate(self.cells):
            for j in range(4):
                self.adjacent[self.face(i, j)].append(i)
        self.stress = motion["stress_Pa"]
        self.limit = law["max_difference_Pa"]
        self.scale = np.pi*law["coefficient_per_Pa"]/law["wavelength_m"]

    def face(self, i, j):
        return tuple(sorted(int(k) for k in np.delete(self.cells[i], j)))

    def entry(self, face, point):
        if self.quadratic:
            i, = self.adjacent[face]
            return float(self.quadratic.cell(i)(point)[1])
        ids = list(face)
        a, b, c = self.nodes[ids]
        u, v = np.linalg.lstsq(np.column_stack((b-a, c-a)), point-a, rcond=None)[0]
        return float(np.array([1-u-v, u, v]) @ self.n[ids])

    def follow(self, face, point, direction):
        from ._lens_trace import _basis
        basis = _basis(direction)
        # Use optical parameter dt = ds/n. Momentum p = n*d, dp/dt = n grad n.
        n0 = self.entry(face, point)
        y = np.r_[point, n0*direction, 0., 0., basis.ravel(), np.eye(2).ravel(), np.zeros(4)]
        i, = self.adjacent[face]
        records = []
        for _ in range(4*len(self.cells)):
            ids = self.cells[i]
            xyz = self.nodes[ids]
            inv = np.linalg.inv((xyz[1:]-xyz[0]).T)
            gradients = np.vstack((-inv.sum(axis=0), inv))
            gradient = self.n[ids] @ gradients
            xx, yy, zz, xy, yz, zx = self.stress[i]
            sigma = np.array([[xx, xy, zx], [xy, yy, yz], [zx, yz, zz]])

            def linear(x):
                w = inv @ (x-xyz[0])
                return np.r_[1-w.sum(), w], None, gradient, sigma, gradients

            sample = self.quadratic.cell(i) if self.quadratic else linear

            def ode(t, state):
                p = state[3:6]
                n = np.linalg.norm(p)
                d = p/n
                frame = state[8:14].reshape(3, 2)
                _, _, g, tensor, _ = sample(state[:3])
                stress = frame.T @ tensor @ frame
                h = 2*stress-np.trace(stress)*np.eye(2)
                real, imag = state[14:].reshape(2, 2, 2)
                return np.r_[p, n*g, n, n*n,
                             -np.outer(d, g @ frame).ravel(),
                             -n*self.scale*(h @ imag).ravel(), n*self.scale*(h @ real).ravel()]

            def exit_event(j):
                def event(t, state):
                    return sample(state[:3])[0][j]
                event.direction = -1
                event.terminal = True
                return event

            span = np.linalg.norm(np.ptp(xyz, axis=0))
            limit = 4*span/min(self.n[ids])
            prev = y
            path = solve_ivp(ode, (0., limit), y, method="DOP853",
                             events=[exit_event(j) for j in range(4)],
                             rtol=1e-10, atol=1e-13, max_step=limit/16)
            if path.status != 1 or path.t[-1] <= 0:
                raise ValueError("unresolved gradient ray crossing")
            y = path.y[:, -1]
            w, local, _, _, physical = sample(y[:3])
            if np.count_nonzero(w < 1e-9) != 1:
                raise ValueError("ambiguous gradient ray edge")
            face = self.face(i, int(np.argmin(w)))
            n = float(local if self.quadratic else w @ self.n[ids])
            direction = y[3:6]/np.linalg.norm(y[3:6])
            frames = path.y[8:14].T.reshape(-1, 3, 2)
            tensors = sigma
            if self.quadratic:
                tensors = np.array([sample(point)[3] for point in path.y[:3].T])
            transverse = frames.transpose(0, 2, 1) @ tensors @ frames
            peak = np.max(np.ptp(np.linalg.eigvalsh(transverse), axis=1))
            if peak > self.limit:
                raise ValueError("ray exceeds max_difference_Pa")
            records.append(dict(cell=i, length_m=float(y[6]-prev[6]), index=[n0, n],
                                point_m=y[:3].tolist(), direction=direction.tolist(),
                                sampled_difference_Pa=float(peak), evaluations=path.nfev))
            if face in self.boundary:
                a, b, c = self.nodes[list(face)]
                normal = np.cross(b-a, c-a)
                if self.quadratic:
                    normal = physical[np.argmin(w)]
                normal /= np.linalg.norm(normal)
                j = self.boundary[face]
                hit = j, [j], y[:3], normal, normal[None, :]
                frame = y[8:14].reshape(3, 2)
                real, imag = y[14:].reshape(2, 2, 2)
                operator = frame @ (real+1j*imag) @ basis.T
                report = dict(segments=records, optical_path_m=float(y[7]),
                              transverse_basis=basis.tolist(), exit_basis=frame.tolist())
                if self.quadratic:
                    report.update(temperature=self.quadratic.temperature,
                                  displacement=self.quadratic.displacement)
                return hit, direction, operator, report, n
            others = [k for k in self.adjacent[face] if k != i]
            if len(others) != 1:
                raise ValueError("nonmanifold gradient path")
            i, n0 = others[0], n
        raise ValueError("unresolved gradient trajectory")
