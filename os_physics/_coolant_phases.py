"""Split dilute gas enthalpy, stirred vessels and jacket heat on the mean clock."""
from math import fsum

import numpy as np

from . import coolant_bubbles
from ._coolant_exchange import Exchange, _positive


class Phases:
    def __init__(self, tanks, jacket, *, tank_class_K, pipe_class_K, relaxation_s_inv,
                 tank_displacement=False, pipe_displacement=False):
        self.t = tanks
        self.capacity = np.array(jacket["capacity_J_K"], float)
        self.cp = tanks.R*tanks.gamma/(tanks.gamma-1)
        self.exponent = (tanks.gamma-1)/tanks.gamma
        self.rate = relaxation_s_inv
        self.temp = _positive(tank_class_K, tanks.mass.shape)
        if type(tank_displacement) is not bool:
            raise ValueError("tank_displacement must be boolean")
        self.displace = tank_displacement
        self.check()
        if self.displace:
            for i, wall in tanks.walls.items():
                wall.cv *= self.fraction[i]
        if len(pipe_class_K) != len(tanks.pipes):
            raise ValueError("give class temperatures for every pipe")
        self.line = []
        used = set()
        for pipe, ids, temp in zip(tanks.pipes, tanks.nodes, pipe_class_K):
            capacity = tanks.heat*coolant_bubbles._volume(pipe)
            if (used.intersection(ids) or
                    not np.allclose(np.asarray(jacket["capacity_J_K"])[ids], capacity,
                                    rtol=1e-12, atol=0)):
                raise ValueError("give distinct liquid nodes with full carrier capacity")
            used.update(ids)
            self.line.append(_positive(temp, (pipe["cells"], 2)))
        self.mass = [coolant_bubbles._mass(p["mixture"]["cell_kg"], p["cells"])
                     for p in tanks.pipes]

        if type(pipe_displacement) is not bool or pipe_displacement and not self.displace:
            raise ValueError("boolean pipe_displacement requires tank_displacement when enabled")
        self.pipe = None
        if pipe_displacement:
            from ._coolant_inventory import Inventory
            self.pipe = Inventory(self)

    def check(self):
        t = self.t
        if not np.all((t.mass*self.temp).sum(axis=1)*t.R < t.volume*t.pressure):
            raise ValueError("hot suspended gas exhausts tank volume")

        if self.displace:
            free = t.capacity-t.volume
            self.fraction = 1-(t.mass*self.temp).sum(axis=1)*t.R/(free*t.pressure)
            if not np.all(self.fraction > 0):
                raise ValueError("suspended gas exhausts sealed cushion, reduce step or charge")

    def reference(self, i, temp):
        m = self.mass[i]
        average = np.divide((m*self.line[i]).sum(axis=1), m.sum(axis=1),
                            out=np.array(temp, float)[self.t.nodes[i]], where=m.sum(axis=1)>0)
        return dict(pressure_Pa=float(np.mean(self.t.pressure[self.t.pipes[i]["ends"]])),
                    gas_K=average.tolist())

    def prepare(self, lines, feeds, jacket, dt):
        # Each job spans exactly one jacket window or detected reversal piece.
        # Advect liquid here once. The following jacket solve has no streams.
        t = self.t
        self.initial = list(jacket.temp)
        if self.pipe:
            jacket.network["capacity_J_K"] = self.capacity.tolist()
        liquid = np.array(jacket.temp, float)
        jobs = []
        for i, ((pipe, spec, mix, ids), feed, (a, _, _)) in enumerate(zip(lines, feeds, t.routes)):
            if not isinstance(spec["source"], str) or not spec["source"].strip():
                raise ValueError("coolant requires source")
            scale = (mix["pressure_Pa"]/t.pressure[a])**self.exponent
            cmd = dict(feed, duration_s=dt, inlet_class_K=self.temp[a]*scale)
            exchange = dict(liquid_K=liquid[ids], liquid_cp_J_kgK=spec["cp_J_kgK"],
                            relaxation_s_inv=self.rate, class_K=self.line[i])
            if self.pipe:
                exchange["liquid_fraction"] = self.pipe.liquid[i]/coolant_bubbles._volume(pipe)
            options = {k:v for k,v in spec.items() if k not in ("cp_J_kgK", "source")}
            row = next(coolant_bubbles.history(
                pipe=pipe, commands=[cmd], initial_kg=self.mass[i], gas_K=feed["inlet_K"],
                pressure_Pa=mix["pressure_Pa"], gas_R_J_kgK=t.R, gamma=t.gamma,
                exchange=exchange, **options))
            liquid[ids] = row["exchange"]["liquid_K"]
            jobs.append(iter([row]))
        jacket.temp = liquid.tolist()
        return jobs

    def collect(self, records, budget):
        t = self.t
        pressure = t.pressure
        old = self.cp*t.mass*self.temp
        retained = old*(1-t.withdrawn/t.volume)[:, None]
        energy = retained.copy()
        gains = [[r["exchange"]["outlet_J"][2]-r["exchange"]["inlet_J"][2]] for r in records]
        state = budget["tanks"] = t.collect(records, gains)
        scale = (t.pressure/pressure)**self.exponent
        work = []
        separated = []
        changes = []
        for i, (r, (a, b, _)) in enumerate(zip(records, t.routes)):
            x = r["exchange"]
            p = r["mixture"]["pressure_Pa"]
            # Incoming gas goes from old tank pressure to old line pressure.
            # Outgoing gas enters the receiver at its new pressure.
            entry = self.cp*self.temp[a]*r["inlet_kg"]
            if self.displace:
                # All tank gas first passed through the mean adiabatic stroke.
                entry *= scale[a]
            leave = np.asarray(x["outlet_J"][:2])
            delivered = leave*(t.pressure[b]/p)**self.exponent
            energy[b] += delivered
            work.extend([sum(x["inlet_J"][:2]-entry), sum(delivered-leave)])
            x["pressure_Pa"] = p

        # Compress only the retained suspension. All withdrawals used old states.
        correction = retained*(scale-1)[:, None]
        if not self.displace:
            work.extend(correction.flat)
        energy += correction
        liquid_before = t.temp.copy()
        for i, m in enumerate(t.mass):
            gas = dict(gamma=t.gamma, gas_R_J_kgK=t.R, pressure_Pa=t.pressure[i])
            self.temp[i] = np.divide(energy[i], self.cp*m, out=np.full(2, t.temp[i]), where=m>0)
            pair = Exchange(t.pipes[0], t.volume[i], m[None], gas, liquid_K=[t.temp[i]],
                            liquid_cp_J_kgK=t.heat/t.rho, relaxation_s_inv=self.rate,
                            class_K=self.temp[i:i+1])
            pair.start(dict(inlet_K=t.temp[i]), np.zeros(2), 0.)
            pair.relax(m[None], budget["duration_s"])
            _, end = pair.report(m[None])
            t.temp[i] = end["liquid_K"][0]
            self.temp[i] = end["class_K"][0]
        if self.displace:
            # At fixed total gas volume the internal energy increment is
            # incoming minus outgoing enthalpy plus heat. Evaluate transfers
            # at the post-stroke pressure, before equilibrium readjustment.
            free = t.capacity-t.volume
            adiabatic = t.pressure
            delta = (self.cp*t.mass*self.temp-old*scale[:, None]).sum(axis=1)
            heat = np.array([w["to_cushion_J"] if w else 0.
                             for w in state.get("walls", [None]*len(free))])
            t.pressure = adiabatic+(t.gamma-1)*(delta+heat)/free
            if not np.all(np.isfinite(t.pressure) & (t.pressure > 0)):
                raise ValueError("unresolved gas pressure, reduce jacket step")
            self.temp *= ((t.pressure/adiabatic)**self.exponent)[:, None]
            self.check()
            for i, wall in t.walls.items():
                state["walls"][i]["cushion_K"] = (
                    t.pressure[i]*free[i]*self.fraction[i]/((t.gamma-1)*wall.cv))
            state.update(gas_Pa=t.pressure.tolist(), compliance_m3_Pa=t.compliance().tolist(),
                         suspended_m3=(free*(1-self.fraction)).tolist(),
                         cushion_m3=(free*self.fraction).tolist(),
                         adiabatic_Pa=adiabatic.tolist())
            changes.extend(free*(t.pressure-adiabatic)/(t.gamma-1)-heat)
        else:
            self.check()
            changes.extend((self.cp*t.mass*self.temp-old).flat)
        for i, r in enumerate(records):
            x = r["exchange"]
            p = x["pressure_Pa"]
            old_line = self.cp*self.mass[i]*self.line[i]
            self.mass[i] = np.asarray(r["mixture"]["cell_kg"])
            line_scale = (np.mean(t.pressure[t.pipes[i]["ends"]])/p)**self.exponent
            self.line[i] = np.asarray(x["class_K"])*line_scale
            final = self.cp*self.mass[i]*self.line[i]
            work.append(np.sum(final*(1-1/line_scale)))
            changes.extend((final-old_line).flat)
            separated.extend(np.asarray(x["separated_J"]).flat)
            r["final_class_K"] = self.line[i].tolist()
        tank_heat = t.heat*t.volume*(t.temp-liquid_before)
        state.update(liquid_K=t.temp.tolist(), class_K=self.temp.tolist(),
                     liquid_change_J=state["liquid_change_J"]+fsum(tank_heat),
                     heat_to_liquid_J=tank_heat.tolist())
        # Wall operator has its own initial_K and stored_J. Add transport
        # storage to get the complete carrier + wall step.
        advected = fsum(float(c)*(b-a) for c,a,b in zip(
            self.capacity, self.initial, budget["initial_K"]))
        residual = (advected+state["liquid_change_J"]+fsum(changes)
                    +fsum(separated)-fsum(work)-state.get("wall_to_liquid_J", 0.)
                    -fsum(t.mixing))
        budget["phases"] = dict(initial_K=self.initial, transport_liquid_change_J=advected,
                                gas_change_J=fsum(changes), pressure_work_J=fsum(work),
                                separated_J=fsum(separated), transport_error_J=residual)
        if self.pipe:
            self.pipe.remap(self, records, budget)
