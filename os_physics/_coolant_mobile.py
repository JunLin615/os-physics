"""Homogeneous two-class gas transport on staggered, variable-mass columns."""

import numpy as np
from scipy.optimize import root

from ._coolant_cells import Cells, _vector


class Mobile(Cells):
    def __init__(self, tanks, jacket, transport, *, mobile, valves=None):
        super().__init__(tanks, jacket, transport, mobile)
        self.mass = np.vstack([m["cell_kg"] for m in self.mixtures])
        self.captured = np.zeros_like(tanks.mass)
        # Dual faces enclosing each cell, in line order.
        self.a = np.flatnonzero(self.r >= self.n)
        self.b = self.a+1
        self.entry = np.flatnonzero(self.l < self.n)
        self.exit = np.flatnonzero(self.r < self.n)
        self.limit = min(s["max_step_s"] for s in transport)
        count = len(self.faces)
        if valves is None:
            valves = [None]*count
        if len(valves) != count:
            raise ValueError("give one valve or null per pipe")
        self.active = np.array([v is not None for v in valves])
        self.x, self.speed, self.piston, self.port = np.zeros((4, count))
        self.travel, self.leak, self.weight = np.ones((3, count))
        keys = ("position_m", "speed_m_s", "piston_m2", "port_m2",
                "travel_m", "leak_m2", "mass_kg")
        for i in np.flatnonzero(self.active):
            valve = valves[i]
            if set(valve) != set(keys):
                raise ValueError(f"give free valve data {keys}")
            values = _vector([valve[k] for k in keys], len(keys))
            if not 0 <= values[0] <= values[4] or min(values[2:]) <= 0:
                raise ValueError("check valve opening, positive travel, mass and areas")
            (self.x[i], self.speed[i], self.piston[i], self.port[i],
             self.travel[i], self.leak[i], self.weight[i]) = values

    def prepare(self, streams, jacket):
        streams = [dict(s) for s in streams]
        self.force = _vector([s.pop("actuator_N", 0.) for s in streams], len(self.faces))
        if np.any(self.force[~self.active]):
            raise ValueError("apply actuator force only to a valve")
        jobs = super().prepare(streams, jacket)
        # Jet kinetic energy already leaves the last dual column by advection.
        if self.t.ports:
            self.forward[self.exit] = self.t.ports.forward[1]
            self.backward[self.entry] = self.t.ports.backward[0]
        return jobs

    def _dual(self, mass):
        return .5*(np.bincount(self.a, mass, len(self.q))+
                   np.bincount(self.b, mass, len(self.q)))

    def _convect(self, flux, w):
        # Average the two signed mass transfers bounding each cell.
        cross = .5*(flux[self.a]+flux[self.b])
        transfer = cross*np.where(cross >= 0, w[self.a], w[self.b])
        impulse = (np.bincount(self.b, transfer, len(w))-
                   np.bincount(self.a, transfer, len(w)))
        heat = .5*abs(cross)*(w[self.a]-w[self.b])**2
        boundary = np.zeros_like(w)
        for faces, sign in ((self.entry, 1), (self.exit, -1)):
            incoming = sign*flux[faces]
            # Quiescent tank supply, fully mixed discharge.
            impulse[faces] += np.minimum(incoming, 0)*w[faces]
            boundary[faces] = .5*abs(incoming)*w[faces]**2
        return impulse, heat, boundary

    def collect(self, records, budget):
        t, n, dt = self.t, self.n, budget["duration_s"]
        if dt > self.limit*(1+1e-12):
            raise ValueError("reduce jacket step to transport max_step_s")
        l, r = self.l, self.r
        grid = np.array(budget["temperature_K"])
        temp = np.r_[t.temp, grid[self.ids]]
        v = np.r_[t.volume, self.v]
        free = np.r_[t.capacity-t.volume, self.full-self.v]
        start = np.r_[t.pressure, self.p]
        p = start.copy()
        initial_energy = v*temp*t.heat
        # Fixed-volume exchange before donor selection.
        inv = np.divide(1., self.cv, out=np.zeros_like(self.cv),
                        where=self.pockets)+1/(t.heat*self.v)
        gas_temp = np.divide(self.p*free[n:], self.mass_R, out=temp[n:].copy(),
                             where=self.pockets)
        heat = (temp[n:]-gas_temp)*(-np.expm1(-dt*self.h*inv))/inv
        temp[n:] -= heat/(t.heat*self.v)
        p[n:] += np.divide(heat*(t.gamma-1), free[n:], out=np.zeros_like(heat),
                           where=self.pockets)
        alpha = np.r_[np.zeros(n), free[n:]/self.full]
        density = np.vstack([np.zeros((n, 2)), self.mass/self.full[:, None]])
        rho = t.rho*(1-alpha)+density.sum(axis=1)
        m0 = self._dual(rho[n:]*self.full)
        u0 = self.q/self.area
        size = np.r_[t.capacity, self.full]

        def net(f):
            return np.bincount(r, f, len(v))-np.bincount(l, f, len(v))

        def trial(z, output=False):
            w, speed, ratio = np.split(z, [len(l), len(l)+len(self.faces)])
            pressure = p*(1+ratio)
            q = self.area*w
            src = np.where(q >= 0, l, r)
            volume = dt*q
            gas = volume*alpha[src]
            liquid = volume-gas
            flux = volume*rho[src]
            internal = gas*p[src]/(t.gamma-1)
            # Delta U = net(Hgas) - net(p Qgas dt) + p net(Q dt).
            compression = pressure*net(volume)
            delta = net(liquid)
            balance = (ratio*free-(1+ratio)*delta-
                       (t.gamma-1)*(net(internal)+compression)/p)
            m1 = m0+self._dual(net(flux)[n:])
            if np.any(m1 <= 0):
                raise ValueError("exhausted dual mass, reduce jacket step")
            # Square-root mass average gives an exact kinetic chain rule.
            u1 = w+np.sqrt(m0/m1)*(w-u0)
            advected, mixing, jet = self._convect(flux, w)
            port = np.where(q >= 0, self.forward, self.backward)*q*abs(q)
            drag = port+(self.linear+self.quad*abs(q))*q
            drive = pressure[l]-pressure[r]+self.head-drag
            opening = np.clip((self.x+.5*dt*speed)/self.travel, 0., 1.)
            relative = q[self.entry]-self.piston*speed
            throttle = relative/(self.leak+self.port*opening)
            drop = self.active*.5*t.rho*throttle*abs(throttle)
            drive[self.entry] -= drop
            piston_force = self.force+self.piston*drop
            impulse = dt*self.area*drive
            momentum = m1*u1-m0*u0
            if not output:
                return np.r_[(momentum-impulse-advected)/m0,
                             2*(speed-self.speed)-dt*piston_force/self.weight,
                             balance/size]
            return (pressure, q, src, liquid, flux, internal, compression, delta,
                    m1, u1, advected, mixing, jet, port, drag, relative, drop,
                    impulse, momentum, speed)

        sol = root(trial, np.r_[u0, self.speed, np.zeros_like(p)], tol=1e-11)
        residual = trial(sol.x)
        if not np.all(abs(residual) < 2e-12):
            raise ValueError("unresolved mobile pressure or impulse, reduce jacket step")
        (pressure, q, src, liquid, flux, internal, compression, delta,
         m1, u1, advected, mixing, jet, port, drag, relative, drop,
         impulse, momentum, speed) = trial(sol.x, True)
        final = v+delta
        if np.any(np.bincount(src, abs(liquid), len(v)) >= v):
            raise ValueError("mobile donor exhausted, reduce jacket step")
        carried = dt*q[:, None]*density[src]
        transfer = np.column_stack([net(f) for f in carried.T])
        mass = self.mass+transfer[n:]
        self.captured += transfer[:n]
        self.pockets = mass.sum(axis=1) > 0
        final[n:][~self.pockets] = self.full[~self.pockets]
        if (not np.all(np.isfinite(pressure)) or np.any(mass < 0) or np.any(pressure <= 0) or np.any(final[:n] >= t.capacity)
                or np.any(final[n:][self.pockets] >= self.full[self.pockets])):
            raise ValueError("unresolved mobile inventory or pressure, reduce jacket step")
        position = self.x+dt*speed
        if np.any((position < 0) | (position > self.travel)):
            raise ValueError("free valve exceeds travel, shorten command or use stopped mean model")
        end_speed = 2*speed-self.speed
        valve_energy = .5*self.weight*(end_speed**2-self.speed**2)
        actuator = dt*speed*self.force
        throttle_heat = dt*relative*drop
        losses = dt*q*drag+jet
        losses[self.entry] += throttle_heat
        enthalpy = liquid*temp[src]*t.heat
        energy = v*temp*t.heat+net(enthalpy)+np.bincount(np.where(q >= 0, r, l), losses, len(v))
        energy[n:] += mixing
        temp = energy/(final*t.heat)
        if not np.all((temp > 0) & np.isfinite(temp)):
            raise ValueError("unresolved mobile energy, reduce jacket step")
        kinetic = .5*(m1*u1**2-m0*u0**2)
        shaft = dt*q*self.head
        gas_change = np.sum(pressure*(size-final)-start*free)/(t.gamma-1)
        liquid_change = (energy-initial_energy).sum()
        work = shaft.sum()+actuator.sum()-kinetic.sum()-valve_energy.sum()
        budget["cell_carrier"] = dict(
            evaluations=int(sol.nfev), max_volume_residual=float(np.max(abs(residual[-len(p):]))),
            compression_J=compression.tolist(), gas_change_J=float(gas_change),
            liquid_change_J=float(liquid_change),
            energy_error_J=float(work-gas_change-liquid_change),
            mechanical_error_J=float(work-compression.sum()-losses.sum()-mixing.sum()),
            volume_error_m3=float((final-v).sum()),
            max_impulse_error_N_s=float(np.max(abs(momentum-impulse-advected))))
        t.volume, self.v = final[:n], final[n:]
        t.pressure, self.p = pressure[:n], pressure[n:]
        t.temp, grid[self.ids] = temp[:n], temp[n:]
        self.mass = mass
        self.mass_R = mass.sum(axis=1)*t.R
        self.cv = self.mass_R/(t.gamma-1)
        self.x, self.speed = position, end_speed
        old, self.q = self.q, self.area*u1
        budget["before_carrier_K"] = budget["temperature_K"].copy()
        budget["temperature_K"][:] = grid.tolist()
        budget["tanks"] = dict(liquid_m3=t.volume.tolist(), liquid_K=t.temp.tolist(),
                               gas_Pa=t.pressure.tolist(), compliance_m3_Pa=t.compliance().tolist(),
                               captured_kg=self.captured.tolist(), shaft_J=float(shaft.sum()))
        for i, (row, s, c) in enumerate(zip(records, self.faces, self.cells)):
            row["mixture"]["cell_kg"] = mass[c].tolist()
            row.update(initial_m3_s=old[s].tolist(), midpoint_m3_s=q[s].tolist(),
                       final_m3_s=self.q[s].tolist(), final_m_s=u1[s].tolist(),
                       impulse_N_s=impulse[s].tolist(), momentum_change_N_s=momentum[s].tolist(),
                       advected_N_s=advected[s].tolist(), face_mass_kg=flux[s].tolist(),
                       dual_mass_kg=m1[s].tolist(), face_gas_kg=carried[s].tolist(),
                       gas_enthalpy_J=(t.gamma*internal[s]).tolist(),
                       gas_flow_work_J=((t.gamma-1)*internal[s]).tolist(),
                       loss_J=losses[s].tolist(), kinetic_change_J=kinetic[s].tolist(),
                       mixing_J=mixing[c].tolist(), tank_jet_J=jet[s].tolist(),
                       port_loss_J=(dt*q[s]*port[s]).tolist(), face_enthalpy_J=enthalpy[s].tolist(),
                       pump_work_J=shaft[s].tolist(), heat_to_gas_J=heat[c].tolist(),
                       liquid_m3=self.v[c].tolist())
            if self.active[i]:
                row["valve"] = dict(position_m=float(position[i]), speed_m_s=float(end_speed[i]),
                                    actuator_J=float(actuator[i]), kinetic_change_J=float(valve_energy[i]),
                                    drop_Pa=float(drop[i]), heat_J=float(throttle_heat[i]))
