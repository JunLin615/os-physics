"""Homogeneous two-class gas transport on staggered, variable-mass columns."""

import numpy as np
from scipy.optimize import brentq, root

from ._coolant_cells import Cells, _vector


class Mobile(Cells):
    def __init__(self, tanks, jacket, transport, *, mobile, valves=None, cushion_kg=None):
        super().__init__(tanks, jacket, transport, mobile, suspension=cushion_kg is not None)
        self.cushion = None if cushion_kg is None else _vector(cushion_kg, self.n, True)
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
        self.stops = np.zeros(count, bool)
        self.bounce, self.capture = np.zeros((2, count))
        keys = ("position_m", "speed_m_s", "piston_m2", "port_m2",
                "travel_m", "leak_m2", "mass_kg")
        for i in np.flatnonzero(self.active):
            valve = dict(valves[i])
            if "restitution" in valve and "capture_m_s" in valve:
                self.stops[i] = True
                self.bounce[i], self.capture[i] = _vector(
                    [valve.pop("restitution"), valve.pop("capture_m_s")], 2)
                if not 0 <= self.bounce[i] <= 1 or self.capture[i] < 0:
                    raise ValueError("check restitution in [0,1] and nonnegative capture_m_s")
            if set(valve) != set(keys):
                raise ValueError(f"give valve data {keys} and optionally restitution with capture_m_s")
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

    def _suspension(self):
        t = self.t
        # The cushion and both classes equilibrate at a common gas
        # temperature and pressure. Only dispersed gas can be withdrawn.
        total = self.cushion+t.mass.sum(axis=1)
        free = t.capacity-t.volume
        dispersed = free*(t.mass.sum(axis=1)/total)
        return dispersed, t.pressure*free/(t.R*total)

    def _advance(self, records, budget, *, probe=False, hits=()):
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
        if self.cushion is not None:
            bubbles, _ = self._suspension()
            mixed = t.volume+bubbles
            alpha[:n] = bubbles/mixed
            density[:n] = t.mass/mixed[:, None]
        rho = t.rho*(1-alpha)+density.sum(axis=1)
        m0 = self._dual(rho[n:]*self.full)
        u0 = self.q/self.area
        size = np.r_[t.capacity, self.full]

        def net(f):
            return np.bincount(r, f, len(v))-np.bincount(l, f, len(v))

        rest = self.stops & (self.speed == 0)
        seated, open_end = rest & (self.x == 0), rest & (self.x == self.travel)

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
                # Unilateral support when starting at rest at a stop.
                force = piston_force.copy()
                force[seated] = np.maximum(0., force[seated])
                force[open_end] = np.minimum(0., force[open_end])
                return np.r_[(momentum-impulse-advected)/m0,
                             2*(speed-self.speed)-dt*force/self.weight,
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
        held = ((seated & (self.force+self.piston*drop <= 0)) |
                (open_end & (self.force+self.piston*drop >= 0)))
        speed[held] = 0.
        if probe:
            return speed.copy(), int(sol.nfev)
        final = v+delta
        if np.any(np.bincount(src, abs(liquid), len(v)) >= v):
            raise ValueError("mobile donor exhausted, reduce jacket step")
        carried = dt*q[:, None]*density[src]
        transfer = np.column_stack([net(f) for f in carried.T])
        mass = self.mass+transfer[n:]
        if self.cushion is None:
            self.captured += transfer[:n]
        else:
            t.mass += transfer[:n]
            if np.any(t.mass < 0):
                raise ValueError("tank suspension exhausted, reduce jacket step")
        self.pockets = mass.sum(axis=1) > 0
        final[n:][~self.pockets] = self.full[~self.pockets]
        if (not np.all(np.isfinite(pressure)) or np.any(mass < 0) or np.any(pressure <= 0) or np.any(final[:n] >= t.capacity)
                or np.any(final[n:][self.pockets] >= self.full[self.pockets])):
            raise ValueError("unresolved mobile inventory or pressure, reduce jacket step")
        position = self.x+dt*speed
        end_speed = 2*speed-self.speed
        support = np.where(held, dt*(self.force+self.piston*drop), 0.)
        impact_heat = np.zeros_like(self.x)
        events = []
        for i, bound in hits:
            before = end_speed[i]
            after = -self.bounce[i]*before
            if abs(after) <= self.capture[i]:
                after = 0.
            position[i] = bound
            end_speed[i] = after
            support[i] += self.weight[i]*(before-after)
            impact_heat[i] = .5*self.weight[i]*(before**2-after**2)
            events.append(dict(pipe=int(i), position_m=float(bound), before_m_s=float(before),
                               after_m_s=float(after), support_N_s=float(support[i]),
                               heat_J=float(impact_heat[i])))
        if np.any((position < 0) | (position > self.travel)):
            raise ValueError("valve exceeds travel, reduce step or give restitution and capture_m_s")
        valve_energy = .5*self.weight*(end_speed**2-self.speed**2)
        actuator = dt*speed*self.force
        throttle_heat = dt*relative*drop
        losses = dt*q*drag+jet
        losses[self.entry] += throttle_heat
        enthalpy = liquid*temp[src]*t.heat
        energy = v*temp*t.heat+net(enthalpy)+np.bincount(np.where(q >= 0, r, l), losses, len(v))
        energy[n:] += mixing
        # Fixed stop conducts all collision heat to the first pipe cell.
        energy[r[self.entry]] += impact_heat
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
            mechanical_error_J=float(work-compression.sum()-losses.sum()-mixing.sum()-impact_heat.sum()),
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
        if self.cushion is not None:
            bubbles, gas_temp = self._suspension()
            del budget["tanks"]["captured_kg"]
            budget["tanks"].update(suspended_kg=t.mass.tolist(), gas_K=gas_temp.tolist(),
                                   suspended_m3=bubbles.tolist(), cushion_kg=self.cushion.tolist())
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
                if self.stops[i]:
                    row["valve"].update(support_N_s=float(support[i]), impact_J=float(impact_heat[i]),
                                        held=bool(held[i]))
        return events

    def _first(self, remaining, temperatures):
        """Locate stops on the family of shortened implicit strokes."""
        indices = np.flatnonzero(self.stops)
        instant = [(i, self.x[i]) for i in indices
                   if (self.x[i] == 0 and self.speed[i] < 0)
                   or (self.x[i] == self.travel[i] and self.speed[i] > 0)]
        if instant:
            return 0., instant, 0
        cache = {0.: self.speed}
        evaluations = 0

        def mean(dt):
            nonlocal evaluations
            if dt not in cache:
                cache[dt], count = self._advance(
                    None, dict(duration_s=dt, temperature_K=temperatures), probe=True)
                evaluations += count
            return cache[dt]

        # Also probe a predicted turning point to catch outward/back tracks.
        final = 2*mean(remaining)-self.speed
        roots = []
        for i in indices:
            times = [remaining]
            if self.speed[i]*final[i] < 0:
                times.insert(0, remaining*self.speed[i]/(self.speed[i]-final[i]))
            for bound, sign in ((0., 1.), (self.travel[i], -1.)):
                start = self.x[i]-bound
                if start == 0 and self.speed[i] == 0:
                    continue

                def gap(dt):
                    # Divide away a trivial departure root at t=0.
                    if start == 0:
                        return sign*mean(dt)[i]
                    return sign*(start+dt*mean(dt)[i])

                for dt in times:
                    if gap(dt) <= 0:
                        hit = brentq(gap, 0., dt, xtol=remaining*1e-14)
                        roots.append((hit, i, bound))
                        break
        dt = min((h for h, _, _ in roots), default=remaining)
        hits = [(i, b) for h, i, b in roots if abs(h-dt) <= dt*1e-13]
        return dt, hits, evaluations

    def collect(self, records, budget):
        if not self.stops.any():
            self._advance(records, budget)
            return
        total = budget["duration_s"]
        clock = 0.
        grid = budget["temperature_K"].copy()
        budget["before_carrier_K"] = grid.copy()
        events, segments = [], []
        evaluations = 0
        while clock < total:
            if len(segments) >= 128:
                raise ValueError("unresolved valve impacts, increase capture_m_s or reduce jacket step")
            dt, hits, count = self._first(total-clock, grid)
            evaluations += count
            part = dict(duration_s=dt, temperature_K=grid)
            lines = [dict(mixture=dict(m)) for m in self.mixtures]
            for event in self._advance(lines, part, hits=hits):
                events.append(dict(event, offset_s=clock+dt))
            audit = part["cell_carrier"]
            evaluations += audit["evaluations"]
            for i, line in enumerate(lines):
                line["mixture"].update(self.reference(i, grid))
            segments.append(dict(duration_s=dt, lines=lines, audit=audit,
                                 tanks=part["tanks"], temperature_K=grid.copy()))
            clock = clock+dt if dt < total-clock else total
        budget["temperature_K"][:] = grid
        budget["tanks"] = dict(segments[-1]["tanks"])
        budget["tanks"]["shaft_J"] = sum(seg["tanks"]["shaft_J"] for seg in segments)
        summary = {}
        for key in audit:
            values = [seg["audit"][key] for seg in segments]
            summary[key] = max(values) if key.startswith("max_") else np.sum(values, axis=0).tolist()
        summary.update(evaluations=evaluations, impacts=events)
        if len(segments) > 1:
            summary["segments"] = segments
        budget["cell_carrier"] = summary
        weights = [seg["duration_s"]/total for seg in segments]
        for i, row in enumerate(records):
            parts = [seg["lines"][i] for seg in segments]
            row.update(parts[-1])
            row["initial_m3_s"] = parts[0]["initial_m3_s"]
            row["midpoint_m3_s"] = np.dot(weights, [p["midpoint_m3_s"] for p in parts]).tolist()
            for key in row:
                if key.endswith(("_J", "_N_s")) or key in ("face_gas_kg", "face_mass_kg"):
                    row[key] = np.sum([p[key] for p in parts], axis=0).tolist()
            if self.active[i]:
                valve = row["valve"] = dict(row["valve"])
                for key in valve:
                    values = [p["valve"][key] for p in parts]
                    if key.endswith(("_J", "_N_s")):
                        valve[key] = sum(values)
                    elif key == "drop_Pa":
                        valve[key] = float(np.dot(weights, values))
