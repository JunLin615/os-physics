"""Stirred liquid junctions with independent sealed gas cushions."""
from math import fsum

import numpy as np


class Tanks:
    def __init__(self, tanks, junction, pipes, transport, jacket, initial_mean=None):
        if (not pipes or len(tanks) != len(junction) or any(junction) or not tanks
                or transport is None or len(transport) != len(pipes)
                or jacket is None or any(s is None for s in transport)):
            raise ValueError("give one tank per zero-compliance junction and transport on every pipe")
        self.phases = self.ports = None
        self.mean = initial_mean
        self.pipes = pipes
        self.nodes = jacket["nodes"]
        self.volume = np.array([t["liquid_m3"] for t in tanks], float)
        self.capacity = np.array([t["capacity_m3"] for t in tanks], float)
        self.temp = np.array([t["liquid_K"] for t in tanks], float)
        self.pressure = np.array([t["gas_Pa"] for t in tanks], float)
        self.mass = np.array([t["suspended_kg"] for t in tanks], float)
        if (self.mass.shape != (len(tanks), 2) or not np.isfinite(self.mass).all()
                or np.min(self.mass) < 0 or not np.all(self.capacity > self.volume)
                or any(a.shape != (len(tanks),) or not np.all((a > 0) & np.isfinite(a))
                       for a in (self.volume, self.capacity, self.temp, self.pressure))):
            raise ValueError("check tank state, suspended masses and remaining cushion volume")
        self.rho, cp, self.gamma, self.R = self._fluid(pipes[0], transport[0])
        self.heat = cp*self.rho
        if (not 1 < self.gamma < np.inf or not 0 < self.R < np.inf
                or any(self._fluid(p, s) != (self.rho, cp, self.gamma, self.R)
                       for p, s in zip(pipes, transport))):
            raise ValueError("use the same carrier and gas throughout the loop")

        self.walls = {}
        for i, tank in enumerate(tanks):
            if "wall" in tank:
                from ._coolant_vessel import Wall
                self.walls[i] = Wall(tank, self.gamma)

    @staticmethod
    def _fluid(pipe, spec):
        mix = pipe["mixture"]
        return pipe["density_kg_m3"], spec["cp_J_kgK"], mix["gamma"], mix["gas_R_J_kgK"]

    def check_gas(self):
        if not np.all(self.mass.sum(axis=1)*self.R*self.temp < self.volume*self.pressure):
            raise ValueError("suspended gas exhausts tank liquid volume")

    def compliance(self):
        return (self.capacity-self.volume)/(self.gamma*self.pressure)

    def reference(self, i, temp):
        if self.phases is not None:
            return self.phases.reference(i, temp)
        return dict(pressure_Pa=float(np.mean(self.pressure[self.pipes[i]["ends"]])),
                    gas_K=float(np.mean(np.asarray(temp)[self.nodes[i]])))

    def prepare(self, streams, dt, jacket, solution=None):
        if len(streams) != len(self.pipes):
            raise ValueError("give one tank stream per pipe")
        self.wall_step = dt
        if solution is not None:
            self.mean, self.audit, streams = solution
            self.wall_step = self.audit.get("wall_step_s", dt)
        elif self.mean is not None:
            from ._coolant_mean import advance
            self.mean, self.audit, streams = advance(self, streams, dt, self.mean)
        self.routes = []
        self.withdrawn = np.zeros_like(self.volume)
        feeds = []
        power = np.zeros_like(jacket.power)
        self.losses = []
        for pipe, nodes, stream in zip(self.pipes, self.nodes, streams):
            if set(stream) not in ({"flow_m3_s"}, {"flow_m3_s", "pump_loss_W"}):
                raise ValueError("tank streams require mean flow and optional pump loss only")
            q, loss = stream["flow_m3_s"], stream.get("pump_loss_W", 0.)
            if not np.isfinite(q) or not 0 <= loss < np.inf:
                raise ValueError("give finite flow and nonnegative pump loss")
            a, b = pipe["ends"][::1 if q >= 0 else -1]
            v = abs(q)*dt
            self.withdrawn[a] += v
            self.routes.append((a, b, v))
            feed = self.mass[a]*(v/self.volume[a])
            feeds.append(dict(flow_m3_s=q, inlet_K=self.temp[a], inlet_kg=feed.tolist()))
            power[nodes[0 if q >= 0 else -1]] += loss
            self.losses.append(loss*dt)
        if np.any(self.withdrawn >= self.volume):
            raise ValueError("reduce jacket step to avoid emptying a tank before mixing")
        if self.mean is not None:
            for nodes, heat in zip(self.nodes, self.audit["drag_heat_J"]):
                np.add.at(power, nodes, heat/(dt*len(nodes)))
        self.mixing = np.zeros_like(self.volume)
        self.port_work = 0.
        if self.ports:
            if self.mean is None:
                q = np.array([s["flow_m3_s"] for s in streams])
                self.port_record = self.ports.constant(q, dt)
            else:
                self.port_record = self.audit["ports"]
            self.port_work = fsum(self.port_record["total_J"])
            for ids, (_, b, _), pair, jet in zip(self.nodes, self.routes,
                                                  self.port_record["fitting_J"],
                                                  self.port_record["mixing_J"]):
                power[ids[0]] += pair[0]/dt
                power[ids[-1]] += pair[1]/dt
                self.mixing[b] += jet
        jacket.mean_power = power
        return feeds

    def collect(self, records, heat):
        # Integrate each pipe's outlet enthalpy from its inlet and measured
        # enthalpy gain. All simultaneous withdrawals use the old mixed state.
        remaining = self.volume-self.withdrawn
        new_volume = remaining.copy()
        energy = self.heat*remaining*self.temp + self.mixing
        mass = self.mass*(remaining/self.volume)[:, None]
        separated = np.zeros(2)
        for (a, b, v), row, gains in zip(self.routes, records, heat):
            new_volume[b] += v
            energy[b] += self.heat*v*self.temp[a]+fsum(gains)
            mass[b] += row["outlet_kg"]
            separated += np.sum(row["separated_kg"], axis=0)
        if not np.all(new_volume < self.capacity):
            raise ValueError("mean flow exhausts tank cushion")
        change = new_volume-self.volume
        cushion = self.capacity-self.volume
        ratio = -np.log1p(-change/cushion)
        work = self.pressure*cushion*np.expm1((self.gamma-1)*ratio)/(self.gamma-1)
        pressure = self.pressure*np.exp(self.gamma*ratio)
        mean = np.divide(work, change, out=self.pressure.copy(), where=change != 0)
        drive = [(mean[b]-mean[a])*v for a, b, v in self.routes]
        stored = fsum(energy-self.heat*self.volume*self.temp)
        gas_error = fsum((mass-self.mass).flat) + fsum(
            fsum(r["inlet_kg"])-fsum(r["outlet_kg"]) for r in records)
        self.volume, self.mass, self.pressure = new_volume, mass, pressure
        self.temp = energy/(self.heat*self.volume)
        walls = [None]*len(self.volume)
        for i, wall in self.walls.items():
            split = self.phases is not None and self.phases.displace
            volume = self.capacity[i]-self.volume[i]
            if split:
                volume *= self.phases.fraction[i]
            self.temp[i], heated, walls[i] = wall.advance(
                self.wall_step, self.temp[i], self.heat*self.volume[i],
                pressure[i], volume)
            if not split:
                pressure[i] = heated
        if self.phases is None:
            self.check_gas()
        result = dict(liquid_m3=new_volume.tolist(), liquid_K=self.temp.tolist(),
                    suspended_kg=mass.tolist(), gas_Pa=pressure.tolist(),
                    compliance_m3_Pa=self.compliance().tolist(), separated_kg=separated.tolist(),
                    compression_J=work.tolist(), hydraulic_J=drive, pump_loss_J=self.losses,
                    shaft_J=fsum(drive)+fsum(self.losses)+self.port_work,
                    work_error_J=fsum(drive)-fsum(work), liquid_change_J=stored,
                    heat_error_J=stored-fsum(map(fsum, heat))-fsum(self.mixing),
                    liquid_error_kg=self.rho*fsum(change), junction_gas_error_kg=gas_error)
        if self.ports:
            result.update(ports=self.port_record, mixing_J=self.mixing.tolist())
        if self.walls:
            result["walls"] = walls
            result["wall_to_liquid_J"] = fsum(w["to_liquid_J"] for w in walls if w)
            result["liquid_change_J"] += result["wall_to_liquid_J"]
        if self.mean is not None:
            result["mean"] = self.audit
            pump = fsum(self.audit["pump_work_J"])
            actuator = fsum(self.audit.get("actuator_work_J", ()))
            result["shaft_J"] = pump + fsum(self.losses) + actuator
            result["mean_error_J"] = (pump - fsum(work) - fsum(self.audit["kinetic_change_J"])
                                      - fsum(self.audit["drag_heat_J"]) + actuator - self.port_work
                                      - fsum(self.audit.get("spool_change_J", ())))
        return result
