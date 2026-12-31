"""Closed liquid redistribution through the ports of each bubbly pipe."""

import numpy as np
from scipy.optimize import root

from .coolant_bubbles import _volume


class Inventory:
    def __init__(self, phases):
        t = phases.t
        self.ends = np.array([p["ends"] for p in t.pipes])
        self.area = np.array([p["area_m2"] for p in t.pipes])
        self.volume = np.array([_volume(p) for p in t.pipes])
        p = t.pressure[self.ends].mean(axis=1)
        self.liquid = [v-t.R*(m*k).sum(axis=1)/pressure
                       for v, m, k, pressure in zip(self.volume, phases.mass, phases.line, p)]
        self.refresh(phases)

    def refresh(self, phases):
        t = phases.t
        self.mass = []
        for ids, v, m in zip(t.nodes, self.liquid, phases.mass):
            if not np.all(v > 0):
                raise ValueError("gas exhausts liquid cell volume")
            phases.capacity[ids] = v*t.heat
            self.mass.append(t.rho*v+m.sum(axis=1))
        self.inertia = np.array([sum(m) for m in self.mass])/self.area**2

    def remap(self, phases, records, budget):
        # Gas is already at post-stroke pressure. Solve the extra adiabatic
        # adjustment together with the displaced volume returned to each tank.
        t = phases.t
        free = t.capacity-t.volume
        p = t.pressure[self.ends].mean(axis=1)
        gas = [t.R*(m*k).sum(axis=1)/pressure
               for m, k, pressure in zip(phases.mass, phases.line, p)]
        total = np.array([sum(g) for g in gas])
        initial = np.array([sum(v-u) for v, u in zip(self.volume, self.liquid)])

        def returns(displaced):
            if t.ports:
                return t.ports.returns(displaced)
            return np.column_stack((np.zeros_like(displaced), displaced))

        def ratios(x):
            return (t.pressure*np.exp(x))[self.ends].mean(axis=1)/p

        def residual(x):
            displaced = total*ratios(x)**(-1/t.gamma)-initial
            delta = np.bincount(self.ends.ravel(), returns(displaced).ravel(), len(free))
            return -np.expm1(-x/t.gamma)-delta/free

        solution = root(residual, np.zeros_like(free), tol=1e-11)
        x = solution.x
        if not np.all(abs(residual(x)) < 1e-12):
            raise ValueError("unresolved pipe displacement, reduce jacket step")

        temp = np.array(budget["temperature_K"], float)
        budget["before_displacement_K"] = temp.tolist()
        delta = np.zeros_like(free)
        heat = np.zeros_like(free)
        withdrawn = np.zeros_like(free)
        old_mass = self.mass
        old_inertia = self.inertia
        work = 0.
        outward = returns(total*ratios(x)**(-1/t.gamma)-initial)
        mixing = np.zeros_like(free)
        fitting = np.zeros_like(outward)
        for i, (ratio, ends, ids, row) in enumerate(zip(ratios(x), self.ends, t.nodes, records)):
            a, b = ends
            v = self.liquid[i]
            final = self.volume[i]-gas[i]*ratio**(-1/t.gamma)
            # Positive face flux is towards the second port. Reject if the
            # simultaneous donor-cell sweep would empty any source.
            flux = np.r_[0., np.cumsum(v-final)]-outward[i, 0]
            if np.any(np.maximum(flux[1:], 0)-np.minimum(flux[:-1], 0) >= v):
                raise ValueError("pipe displacement exhausts donor, reduce jacket step")
            donor = np.where(flux >= 0, np.r_[t.temp[a], temp[ids]], np.r_[temp[ids], t.temp[b]])
            enthalpy = flux*donor
            temp[ids] = (v*temp[ids]-np.diff(enthalpy))/final
            transfers = np.array([-flux[0], flux[-1]])
            delta[ends] += transfers
            withdrawn[ends] += np.maximum(0., -transfers)
            heat[ends] += [-enthalpy[0], enthalpy[-1]]
            if t.ports:
                fitting[i], jet = t.ports.return_heat(i, transfers, budget["duration_s"])
                mixing[ends] += jet
                temp[ids[0]] += fitting[i, 0]/(final[0]*t.heat)
                temp[ids[-1]] += fitting[i, 1]/(final[-1]*t.heat)
            self.liquid[i] = final
            work += total[i]*p[i]/phases.exponent*(ratio**phases.exponent-1)
            phases.line[i] *= ratio**phases.exponent
            row.update(final_class_K=phases.line[i].tolist(), liquid_m3=final.tolist(),
                       displacement_faces_m3=flux.tolist(), capacity_J_K=(final*t.heat).tolist())

        if np.any(withdrawn >= t.volume) or np.any(delta >= free):
            raise ValueError("pipe displacement exhausts vessel, reduce jacket step")
        self.refresh(phases)
        tank_work = t.pressure*free*np.expm1(x*phases.exponent)/(t.gamma-1)
        t.temp = (t.volume*t.temp+heat+mixing/t.heat)/(t.volume+delta)
        t.volume += delta
        t.pressure *= np.exp(x)
        phases.temp *= np.exp(x*phases.exponent)[:, None]
        phases.check()
        budget["temperature_K"][:] = temp.tolist()
        state = budget["tanks"]
        for i in t.walls:
            state["walls"][i]["cushion_K"] *= np.exp(x[i]*phases.exponent)
        free = t.capacity-t.volume
        state.update(liquid_m3=t.volume.tolist(), liquid_K=t.temp.tolist(),
                     class_K=phases.temp.tolist(), gas_Pa=t.pressure.tolist(),
                     compliance_m3_Pa=t.compliance().tolist(),
                     suspended_m3=(free*(1-phases.fraction)).tolist(),
                     cushion_m3=(free*phases.fraction).tolist())
        audit = budget["phases"]
        audit.update(return_m3=delta.tolist(), return_liquid_J=(t.heat*heat).tolist(),
                     return_compression_J=tank_work.tolist(), return_pipe_work_J=float(work))
        if t.ports:
            audit.update(return_fitting_J=fitting.tolist(), return_mixing_J=mixing.tolist(),
                         return_loss_work_J=float(fitting.sum()+mixing.sum()))
        if t.mean is None:
            return
        # Uniform superficial speed at the end of the mechanical stroke.
        # Reconstruct signed face mass from a boundary meter and local
        # inventories, accounting for gas removed inside each cell.
        speed = t.mean/self.area
        for i, (row, (_, _, v), u) in enumerate(zip(records, t.routes, speed)):
            vent = np.sum(row["separated_kg"], axis=1)
            change = self.mass[i]-old_mass[i]
            forward = row["outlet_end"] == 1
            gas_in = sum(row["inlet_kg"]) if forward else -sum(row["outlet_kg"])
            left = (1 if forward else -1)*t.rho*v+gas_in
            left += t.rho*row["displacement_faces_m3"][0]
            faces = left-np.r_[0., np.cumsum(change+vent)]
            row.update(face_mass_kg=faces.tolist(), face_momentum_N_s=(faces*u).tolist(),
                       vent_momentum_N_s=(vent*u).tolist(),
                       advected_momentum_N_s=(change*u).tolist())
        audit.update(initial_inertia_kg_m4=old_inertia.tolist(),
                     final_inertia_kg_m4=self.inertia.tolist(),
                     entrainment_J=(.5*(self.inertia-old_inertia)*t.mean**2).tolist())
