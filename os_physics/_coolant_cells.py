"""Staggered liquid columns between trapped ideal-gas pockets and stirred tanks."""

import numpy as np
from scipy.optimize import root

from .coolant_bubbles import _mass, _volume


def _vector(x, n, positive=False):
    y = np.array(x, float)
    if y.shape != (n,) or not np.isfinite(y).all() or (positive and np.min(y) <= 0):
        raise ValueError("check cell carrier dimensions, finite flows and positive states")
    return y


class Cells:
    def __init__(self, tanks, jacket, transport, lines, *, suspension=False):
        t = self.t = tanks
        if (t.walls or (not suspension and t.mass.any()) or len(lines) != len(t.pipes)
                or len(t.nodes) != len(lines)):
            raise ValueError("give one cell carrier per pipe and plain suspension-free tanks")
        self.n = len(t.volume)
        self.cells, self.faces, self.mixtures = [], [], []
        self.ids = []
        pressure, liquid, energy_capacity = [], [], []
        flow, area, inertia, left, right, weights, heat_links = [], [], [], [], [], [], []
        for p, ids, spec, data in zip(t.pipes, t.nodes, transport, lines):
            if (spec["collision_m3_kg_s"] != 0 or np.any(_vector(spec["separation_s_inv"], 2))
                    or not isinstance(spec["source"], str) or not spec["source"].strip()
                    or not 0 < spec["max_step_s"] < np.inf):
                raise ValueError("give source, positive step and zero collision and separation")
            vol = _volume(p)
            k, a = p["cells"], p["area_m2"]
            if (len(ids) != k or set(ids).intersection(self.ids) or len(set(ids)) != k
                    or any(type(i) != int or not 0 <= i < len(jacket["initial_K"]) for i in ids)
                    or not np.allclose(np.array(jacket["capacity_J_K"])[ids], vol*t.heat,
                                       rtol=1e-12, atol=0)):
                raise ValueError("use distinct full-capacity liquid nodes")
            if set(data) != {"pressure_Pa", "gas_K", "face_m3_s", "exchange_W_K"}:
                raise ValueError("give pressure_Pa, gas_K, face_m3_s and exchange_W_K per line")
            mass = _mass(p["mixture"]["cell_kg"], k)
            pr = _vector(data["pressure_Pa"], k, True)
            temp = _vector(data["gas_K"], k, True)
            g = _vector(data["exchange_W_K"], k)
            gas = mass.sum(axis=1)*t.R*temp/pr
            if np.any((gas > 0) & (vol-gas == vol)):
                raise ValueError("unresolved gas volume compared to cell volume")
            if not np.all((gas < vol) & (g >= 0) & ((gas > 0) | (g == 0))):
                raise ValueError("each cell needs liquid and nonnegative exchange only where gas is present")
            self.mixtures.append(dict(cell_kg=mass.tolist(), gamma=t.gamma, gas_R_J_kgK=t.R))
            start = len(pressure)
            self.cells.append(slice(start, start+k))
            self.faces.append(slice(len(left), len(left)+k+1))
            path = [p["ends"][0], *range(self.n+start, self.n+start+k), p["ends"][1]]
            left.extend(path[:-1])
            right.extend(path[1:])
            self.ids.extend(ids)
            pressure.extend(pr)
            liquid.extend(vol-gas)
            energy_capacity.extend(gas*pr/(temp*(t.gamma-1)))
            heat_links.extend(g)
            initial = _vector(data["face_m3_s"], k+1)
            if np.any((gas == 0) & (np.diff(initial) != 0)):
                raise ValueError("initial flows must match across a gas-free cell")
            flow.extend(initial)
            area.extend([a]*(k+1))
            # The end half-columns together contribute one full cell.
            w = np.r_[.5, np.ones(k-1), .5]
            inertia.extend(t.rho*vol*w/a**2)
            weights.extend(w/k)
        self.l, self.r = np.array(left), np.array(right)
        self.q, self.area = np.array(flow), np.array(area)
        self.M, self.weights = np.array(inertia), np.array(weights)
        self.cv, self.h = np.array(energy_capacity), np.array(heat_links)
        self.v, self.p = np.array(liquid), np.array(pressure)
        self.mass_R = self.cv*(t.gamma-1)
        self.pockets = self.cv > 0
        self.full = np.repeat([_volume(p) for p in t.pipes], [p["cells"] for p in t.pipes])

    def reference(self, i, temp):
        gas = np.divide(self.p*(self.full-self.v), self.mass_R,
                        out=np.asarray(temp, float)[self.ids], where=self.pockets)
        return dict(pressure_Pa=self.p[self.cells[i]].tolist(), gas_K=gas[self.cells[i]].tolist())

    def prepare(self, streams, jacket):
        if len(streams) != len(self.faces):
            raise ValueError("give one cell drive per pipe")
        capacity = np.array(jacket.network["capacity_J_K"], float)
        capacity[self.ids] = self.t.heat*self.v
        jacket.network["capacity_J_K"] = capacity.tolist()
        self.head, self.linear, self.quad = np.zeros((3, len(self.q)))
        self.forward, self.backward = np.zeros((2, len(self.q)))
        for i, (s, drive) in enumerate(zip(self.faces, streams)):
            keys = ("pump_rise_Pa", "mean_drag_Pa_s_m3", "quadratic_Pa_s2_m6")
            if set(drive)-set(keys):
                raise ValueError("use constant pump rise and linear or quadratic resistance")
            h, b, c = _vector([drive.get(k, 0.) for k in keys], 3)
            if min(b, c) < 0:
                raise ValueError("give nonnegative liquid resistance")
            self.head[s.start] = h
            self.linear[s], self.quad[s] = b*self.weights[s], c*self.weights[s]
            if self.t.ports:
                for j, d in enumerate((self.t.ports.forward, self.t.ports.backward)):
                    arr = self.backward if j else self.forward
                    arr[s.start], arr[s.stop-1] = d[0,i]+j*d[2,i], d[1,i]+(1-j)*d[2,i]
        return [iter([dict(mixture=dict(m))]) for m in self.mixtures]

    def _step(self, dt, pressure, free):
        # Solve for log compression. At a trial compression the integral
        # adiabatic pressures are known and each momentum law is monotone.
        gamma = self.t.gamma
        impedance = 2*self.M/dt+self.linear
        elastic = free > 0
        # Liquid-only cells impose zero divergence. Their scaled unknown
        # is the midpoint pressure increment, a Lagrange multiplier.
        scale = np.where(elastic, free, np.r_[self.t.volume, self.full])

        def solve_faces(u):
            x = np.where(elastic, u, 0.)
            z = (gamma-1)*x
            average = np.divide(np.expm1(z), (gamma-1)*(-np.expm1(-x)),
                                out=np.ones_like(x), where=elastic & (x != 0))
            avg = pressure*np.where(elastic, average, 1+u)
            drive = avg[self.l]-avg[self.r]+self.head
            rhs = 2*self.M*self.q/dt+drive
            coeff = self.quad+np.where(rhs >= 0, self.forward, self.backward)
            q = 2*rhs/(impedance+np.sqrt(impedance**2+4*coeff*abs(rhs)))
            return q, drive, coeff

        def residual(x):
            q = solve_faces(x)[0]
            change = np.bincount(self.r, q, len(x))-np.bincount(self.l, q, len(x))
            return dt*change/scale+np.expm1(-np.where(elastic, x, 0.))

        sol = root(residual, np.zeros_like(free), tol=1e-11)
        x = sol.x
        if not np.all(abs(residual(x)) < 1e-11):
            raise ValueError("unresolved trapped gas compression, reduce jacket step")
        q, drive, coeff = solve_faces(x)
        loss = (self.linear+coeff*abs(q))*q
        return q, x, drive-loss, dt*loss*q

    def collect(self, records, budget):
        t, n, dt = self.t, self.n, budget["duration_s"]
        grid = np.array(budget["temperature_K"])
        gas = self.full-self.v
        temp = np.r_[t.temp, grid[self.ids]]
        v = np.r_[t.volume, self.v]
        free = np.r_[t.capacity-t.volume, gas]
        pressure = np.r_[t.pressure, self.p]
        start_temp, start_pressure = temp.copy(), pressure.copy()
        # Exact isochoric heat exchange preceding the adiabatic stroke.
        inv = np.divide(1., self.cv, out=np.zeros_like(self.cv),
                        where=self.pockets)+1/(t.heat*self.v)
        gas_temp = np.divide(self.p*gas, self.mass_R, out=temp[n:].copy(), where=self.pockets)
        heat = (temp[n:]-gas_temp)*(-np.expm1(-dt*self.h*inv))/inv
        temp[n:] -= heat/(t.heat*self.v)
        pressure[n:] += np.divide(heat*(t.gamma-1), gas, out=np.zeros_like(gas),
                                  where=self.pockets)
        q, x, force, dissipation = self._step(dt, pressure, free)
        src, dst = np.where(q >= 0, self.l, self.r), np.where(q >= 0, self.r, self.l)
        volume = abs(q)*dt
        remaining = v-np.bincount(src, volume, len(v))
        if np.min(remaining) <= 0:
            raise ValueError("cell carrier exhausts donor, reduce jacket step")
        enthalpy = dt*q*t.heat*temp[src]
        final = remaining+np.bincount(dst, volume, len(v))
        elastic = free > 0
        final[~elastic] = v[~elastic]
        if np.any(elastic & (final >= v+free)):
            raise ValueError("cell carrier exhausts gas, reduce jacket step")
        energy = remaining*temp*t.heat+np.bincount(dst, volume*temp[src]*t.heat+dissipation, len(v))
        actual = -np.log1p(np.divide(v-final, free, out=np.zeros_like(v), where=elastic))
        compression = pressure*free*np.expm1((t.gamma-1)*actual)/(t.gamma-1)
        pressure *= np.where(elastic, np.exp(t.gamma*actual), 1+x)
        if not np.all((pressure > 0) & np.isfinite(pressure)):
            raise ValueError("nonpositive or unresolved pressure in cell carrier")
        temp = energy/(t.heat*final)
        t.pressure, self.p = pressure[:n], pressure[n:]
        t.volume, self.v = final[:n], final[n:]
        t.temp, grid[self.ids] = temp[:n], temp[n:]
        budget["before_carrier_K"] = budget["temperature_K"].copy()
        budget["temperature_K"][:] = grid.tolist()
        old, self.q = self.q, 2*q-self.q
        kinetic = .5*self.M*(self.q**2-old**2)
        impulse = dt*self.area*force
        momentum = self.area*self.M*(self.q-old)
        shaft = dt*q*self.head
        port_loss = dt*abs(q)**3*np.where(q >= 0, self.forward, self.backward)
        for row, s, ids in zip(records, self.faces, self.cells):
            row.update(initial_m3_s=old[s].tolist(), midpoint_m3_s=q[s].tolist(),
                       final_m3_s=self.q[s].tolist(), final_m_s=(self.q[s]/self.area[s]).tolist(),
                       impulse_N_s=impulse[s].tolist(), momentum_change_N_s=momentum[s].tolist(),
                       loss_J=dissipation[s].tolist(), kinetic_change_J=kinetic[s].tolist(),
                       port_loss_J=port_loss[s].tolist(), face_enthalpy_J=enthalpy[s].tolist(),
                       pump_work_J=shaft[s].tolist(), heat_to_gas_J=heat[ids].tolist(),
                       liquid_m3=self.v[ids].tolist())
        budget["tanks"] = dict(liquid_m3=t.volume.tolist(), liquid_K=t.temp.tolist(),
                               gas_Pa=t.pressure.tolist(), compliance_m3_Pa=t.compliance().tolist(),
                               shaft_J=float(shaft.sum()))
        liquid_change = t.heat*np.sum(final*temp-v*start_temp)
        gas_change = np.sum(pressure*(free+(v-final))-start_pressure*free)/(t.gamma-1)
        budget["cell_carrier"] = dict(
            compression_J=compression.tolist(), gas_change_J=float(gas_change),
            liquid_change_J=float(liquid_change),
            energy_error_J=float(shaft.sum()-kinetic.sum()-liquid_change-gas_change),
            mechanical_error_J=float(shaft.sum()-compression.sum()-kinetic.sum()-dissipation.sum()),
            volume_error_m3=float((final-v).sum()),
            max_impulse_error_N_s=float(np.max(abs(momentum-impulse))))
