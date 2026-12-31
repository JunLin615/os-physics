"""Implicit pulse heat balance on the same material contact traces."""
import numpy as np
from scipy.sparse import diags

from . import solid, surface_contact
from .import_contact import _step


class PulseHeat:
    def __init__(self, case, stage, row, x, links, index, area, params, baths, G, surfaces, *,
                 friction_heat_to_faces, heaters=(), retrace=False,
                 blade_sweeps=None, straps=(), tolerance_K=1e-9, max_coupling=20):
        if "times_s" not in case.get("thermal", {}):
            raise ValueError("pulse heat needs transient thermal preload")
        if (type(tolerance_K) not in (float, int) or not 0 < tolerance_K < np.inf
                or type(max_coupling) is not int or max_coupling < 1):
            raise ValueError("check positive tolerance_K and max_coupling")
        share = surface_contact._array(friction_heat_to_faces, (len(case["patches"]),),
                                       "friction_heat_to_faces")[index]
        if np.any((share < 0) | (share > 1)):
            raise ValueError("use friction_heat_to_faces fractions in [0,1]")
        self.deposit = G.maximum(0).T @ diags(share) - G.minimum(0).T @ diags(1-share)
        self.heaters = []
        for heater in heaters:
            if set(heater) != {"face", "times_s", "increment_W"}:
                raise ValueError("pulse heater requires face, times_s and increment_W")
            count = len(heater["times_s"])
            clock = surface_contact._array(heater["times_s"], (count,), "heater times_s")
            if count < 2 or clock[0] < 0 or np.any(np.diff(clock) <= 0):
                raise ValueError("increase heater times_s on the mechanical clock")
            power = surface_contact._array(heater["increment_W"], (count-1,), "increment_W")
            unit = _step(x, {}, surfaces, heaters=[dict(face=heater["face"], power_W=1.)])
            self.heaters.append((clock, power, np.asarray(unit["extra_power_W"])))
        self.tolerance = tolerance_K
        self.limit = max_coupling
        self.area, self.params, self.baths, self.G = area, params, baths, G
        self.initial = np.asarray(row["temperature_K"])
        self.previous = self.initial
        self.extra = np.asarray(case["steps"][stage].get("extra_power_W", np.zeros(len(x))))
        self.beams = {}
        if type(retrace) is not bool:
            raise ValueError("use boolean pulse retrace")
        if retrace:
            meta = case["metadata"]
            tracking = meta.get("retrace") or {}
            self.surfaces = surfaces
            self.xyz = x
            self.start = np.asarray(row["structure"]["deformed_m"])
            self.stage = stage
            self.settings = tracking.get("settings", {})
            for projection in tracking.get("projections", []):
                if projection["stage"] != stage:
                    continue
                name = projection["beam"]
                beam = meta["beams"][name]
                faces = np.asarray(surfaces[tuple(beam["face"])])
                calc = beam["calculations"][beam["schedule"][stage]]
                self.beams[name] = (faces, calc)
                self.extra = self.extra - np.asarray(projection["applied_W"])
            if not self.beams:
                raise ValueError("pulse retrace requires a retraced illuminated equilibrium stage")
        from ._blade_sweep import Sweep
        self.sweeps = {}
        for name, spec in (blade_sweeps or {}).items():
            if name not in self.beams or name not in (self.settings.get("blades") or {}):
                raise ValueError("blade_sweeps require an active retraced blade")
            face = self.settings["blades"][name]["face"]
            self.sweeps[name] = Sweep(surfaces[tuple(face)], **spec)

        # Massless straps between area-weighted face means. The same trace
        # scatters equal and opposite power, leaving external input unchanged.
        self.straps = []
        for strap in straps:
            k = strap["conductance_W_K"]
            if set(strap) != {"from_face", "to_face", "conductance_W_K"} or (
                    type(k) not in (int, float) or not 0 < k < np.inf):
                raise ValueError("give two strap faces and positive conductance_W_K")
            weights = [np.asarray(_step(x, {}, surfaces, heaters=[
                dict(face=strap[key], power_W=1.)])["extra_power_W"])
                for key in ("from_face", "to_face")]
            self.straps.append((weights[0]-weights[1], k))
        if self.straps:
            from scipy.sparse import vstack, csr_matrix
            self.G = vstack([G, csr_matrix([w for w, _ in self.straps])], format="csr")
            self.baths = np.r_[baths, np.zeros(len(self.straps))]
        s = case["structure"]
        materials = [dict(m) for m in s["materials"]]
        laws = [solid._expansion(m) for m in materials]
        structure = dict(s, materials=materials, alpha_laws=laws)
        records = solid._assemble(**structure)[4]
        self.expansion = surface_contact._expansion(structure, records, x.size)
        self.elastic = np.stack([r[2] for r in records])
        self.balance = surface_contact._thermal(structure, x, links=links, **case["thermal"])[0]

    def grid(self, times):
        if any(clock[-1] > times[-1] for clock, _, _ in self.heaters):
            raise ValueError("heater times_s extend beyond the mechanical pulse")
        clocks = [s.times for s in self.sweeps.values()]
        if any(clock[-1] != times[-1] for clock in clocks):
            raise ValueError("end blade times_s at the final pulse time")
        return np.unique(np.concatenate([times]+clocks+[clock for clock, _, _ in self.heaters]))

    def mechanics(self, temperature, links):
        delta = temperature-self.initial
        links.expand(delta, 0.)
        force, strain = self.expansion(delta)
        correction = np.einsum("ijk,ik->ij", self.elastic, strain)
        return force, correction

    def update(self, t, dt, law, anchors, displacement, temperature):
        pressure, shear, _, state, updated, _ = law
        slip = np.where(state == "slip", np.linalg.norm(updated-anchors, axis=1), 0.)
        work = self.area*np.linalg.norm(shear, axis=1)*slip
        deposit = self.deposit @ work
        conductance = self.area*(self.params[5]+self.params[6]*pressure)
        source = self.extra+deposit/dt
        projections = {}
        if self.beams:
            from ._retrace import blade_power, project
            moved = self.start + displacement.reshape(-1, 3)
            settings = self.settings
            for name, (faces, calc) in self.beams.items():
                blade = (settings.get("blades") or {}).get(name)
                if name in self.sweeps:
                    power, projections[name] = self.sweeps[name].integrate(
                        t, dt, self.xyz, moved, temperature, self.stage, name, faces,
                        np.asarray(settings["directions"][name]), calc, settings["upstream_m"],
                        settings.get("absorption") or {}, settings.get("stacks") or {},
                        blade, self.surfaces)
                    source += power
                    continue
                power, hits = project(self.xyz, moved, temperature, self.stage, name,
                                      faces, np.asarray(settings["directions"][name]), calc,
                                      settings["upstream_m"], settings.get("absorption") or {},
                                      settings.get("stacks") or {}, blade, self.surfaces)
                source += power
                projections[name] = dict(nodal_W=power.tolist(), hits=hits,
                                         absorbed_J=float(power.sum()*dt))
                if blade:
                    projections[name]["blade_J"] = blade_power(hits)*dt
        increments = []
        for clock, power, unit in self.heaters:
            # Right endpoint of the accepted interval. Off outside the schedule.
            j = clock.searchsorted(t)-1
            watts = float(power[j]) if 0 <= j < len(power) else 0.
            source += watts*unit
            increments.append(watts)
        all_k = np.r_[conductance, [k for _, k in self.straps]]
        target, fields = self.balance(self.G, self.baths, all_k,
                                      source, self.previous, dt)
        fields.update(heater_increment_W=increments, friction_J=float(work.sum()), friction_nodal_J=deposit.tolist(),
                      slip_m=slip.tolist(), conductance_W_K=conductance.tolist())
        if self.straps:
            flow = fields["heat_out_W"]
            fields["strap_J"] = [dt*w for w in flow[len(conductance):]]
            del flow[len(conductance):]
        if projections:
            fields["projections"] = projections
        return target, fields
