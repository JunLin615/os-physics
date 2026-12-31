"""Small-motion tension-only links with distributed bearing on tagged faces."""
from itertools import combinations

import numpy as np
from scipy.sparse import coo_matrix, diags


class Ties:
    def __init__(self, x, cells, ties, coupled):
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
        self.thermal = {}
        self.cores = {}
        self.guides = {}
        self.mass = np.zeros(len(x))
        self.capacity = np.zeros(len(x))
        rows, cols, values = [], [], []
        for i, tie in enumerate(ties):
            if set(tie)-{"radial", "mass_kg", "alpha_per_K", "conductance_W_K", "capacity_J_K", "core_initial_K"} != {"a", "b", "stiffness_N_m"}:
                raise ValueError("tie requires a, b and stiffness_N_m")
            k = tie["stiffness_N_m"]
            if type(k) not in (int,float) or not 0 < k < np.inf:
                raise ValueError("positive finite tie stiffness_N_m required")
            left, right = bearing(tie["a"]), bearing(tie["b"])
            mass = tie.get("mass_kg", 0.)
            if type(mass) not in (int, float) or not 0 <= mass < np.inf:
                raise ValueError("use finite nonnegative tie mass_kg")
            for ids, weights, _ in (left, right):
                np.add.at(self.mass, ids, .5*mass*weights)
            delta = right[2]-left[2]
            length = np.linalg.norm(delta)
            if set(left[0]) & set(right[0]) or not 0 < length < np.inf:
                raise ValueError("tie needs disjoint bearings and distinct centroids")
            if "radial" in tie:
                from ._radial import Guide
                self.guides[i] = Guide(x, left, right, **tie["radial"])
            if "alpha_per_K" in tie or "conductance_W_K" in tie:
                alpha = tie.get("alpha_per_K", 0.)
                g = tie.get("conductance_W_K", 0.)
                if (not coupled or type(alpha) not in (int, float) or not np.isfinite(alpha)
                        or type(g) not in (int, float) or not 0 <= g < np.inf):
                    raise ValueError("tie thermal properties require thermal, finite alpha_per_K "
                                     "and nonnegative conductance_W_K")
                self.thermal[i] = (left[:2], right[:2], alpha*length, g)
            if "core_initial_K" in tie:
                initial = tie["core_initial_K"]
                if (type(initial) not in (float, int) or not 0 < initial < np.inf
                        or "capacity_J_K" not in tie or not tie.get("conductance_W_K")):
                    raise ValueError("core_initial_K needs positive K, capacity and conductance")
            if "capacity_J_K" in tie:
                cap = tie["capacity_J_K"]
                if not coupled or type(cap) not in (int, float) or not 0 < cap < np.inf:
                    raise ValueError("use positive finite thermal tie capacity_J_K")
                if "core_initial_K" in tie:
                    ids = np.r_[left[0], right[0]]
                    weights = .5*np.r_[left[1], right[1]]
                    trace = coo_matrix((weights, (np.zeros_like(ids), ids)), shape=(1, len(x))).tocsr()
                    self.cores[i] = (trace, cap, 4*g, initial)
                else:
                    for ids, w, _ in (left, right):
                        np.add.at(self.capacity, ids, .5*cap*w)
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
        self.imposed = a
        self.shortening = a.astype(float)

    def conduction(self, n):
        rows, cols, values = [], [], []
        for i, (a, b, _, g) in self.thermal.items():
            for sign, (ids, w) in ((1, a), (-1, b)):
                rows.extend([i]*len(ids))
                cols.extend(ids)
                values.extend(sign*np.sqrt(g)*w)
        op = coo_matrix((values, (rows, cols)), shape=(len(self.k), n)).tocsr()
        op.eliminate_zeros()
        return op.T @ op

    def core_operator(self, dt, matrix, supply):
        # Two half rods each conduct 2g. The differential term g is
        # already in conduction(). Eliminate the common core temperature.
        for trace, cap, h, previous in self.cores.values():
            effective = h*cap/(cap+h*dt)
            matrix = matrix + effective*(trace.T @ trace)
            supply = supply + trace.T @ np.array([effective*previous])
        return matrix, supply

    def core_state(self, temperature, dt):
        states = []
        for i, (trace, cap, h, previous) in self.cores.items():
            mean = (trace @ temperature)[0]
            power = 0. if dt is None else h*cap/(cap+h*dt)*(mean-previous)
            value = mean if dt is None else previous+power*dt/cap
            states.append(dict(tie=i, core_K=float(value), storage_W=float(power)))
        return states

    def commit(self, states):
        for state in states:
            i = state["tie"]
            self.cores[i] = (*self.cores[i][:3], state["core_K"])

    def expand(self, temperature, reference, dt=None, core_delta=None):
        self.expansion = {}
        for i, (a, b, coefficient, _) in self.thermal.items():
            ta, tb = [w @ temperature[ids] for ids, w in (a, b)]
            mean = (ta+tb)/2-reference
            if i in self.cores:
                if core_delta is not None:
                    mean = core_delta[i]
                elif dt is not None:
                    _, cap, h, previous = self.cores[i]
                    mean = (cap*(previous-reference)+h*dt*mean)/(cap+h*dt)
            length = coefficient*mean
            self.shortening[i] = self.imposed[i]-length
            self.expansion[i] = float(length)

    def force(self, u):
        return self.k*np.maximum(self.B @ u+self.shortening, 0.)

    def tangent(self, u):
        return self.B.T @ diags(self.k*((self.B @ u+self.shortening) > 0)) @ self.B

    def radial(self, u):
        return sum((g.G.T @ g.force(u) for g in self.guides.values()), 0.)

    def report(self, u, temperature):
        temperature = np.asarray(temperature)
        result = [dict(centroids_m=self.centers[i], axis=self.axis[i].tolist(),
                     separation_change_m=float(delta), tension_N=float(force),
                     force_on_a_N=(force*self.axis[i]).tolist(),
                     energy_J=float(.5*force**2/self.k[i]))
                  for i, (delta, force) in enumerate(zip(self.B @ u, self.force(u)))]
        for i, guide in self.guides.items():
            result[i]["radial"] = guide.report(u)
        for i, (a, b, _, g) in self.thermal.items():
            ta, tb = [w @ temperature[ids] for ids, w in (a, b)]
            result[i].update(bearings_K=[float(ta), float(tb)], heat_a_to_b_W=float(g*(ta-tb)),
                             expansion_m=self.expansion[i])
        return result
