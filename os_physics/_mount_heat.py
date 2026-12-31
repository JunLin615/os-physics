"""Implicit pulse heat balance on the same material contact traces."""
import numpy as np
from scipy.sparse import diags

from . import _radiation, solid, surface_contact
from .import_contact import _step


class PulseHeat:
    def __init__(self, case, stage, row, x, links, index, area, params, baths, G, surfaces, *,
                 friction_heat_to_faces, heaters=(), retrace=False, inertial=None,
                 blade_sweeps=None, straps=(), bonds=(), opening_substeps=None, damping_fraction=None,
                 tolerance_K=1e-9, max_coupling=20):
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
        self.fluid = row.get("coolant_streams")
        self.interval = stage
        self.core_initial = {s["tie"]: s["core_K"] for s in row.get("tie_cores", [])}
        self.tie_mass = links.mass
        links.commit(row.get("tie_cores", []))
        self.extra = np.asarray(case["steps"][stage].get("extra_power_W", np.zeros(len(x))))
        self.preload = np.asarray(row["structure"]["displacement_m"]).ravel()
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
        self.inertial = None
        self.crossings = False
        self.feedback_step = None
        self.shape_slices = None
        self.feedback_change = None
        if inertial is not None:
            keys = {"velocity_m_s", "substeps", "turns", "crossings", "feedback_step_s", "shape_slices",
                    "feedback_change_K"}
            if not retrace or not isinstance(inertial, dict) or set(inertial)-keys:
                raise ValueError(f"inertial requires retrace and optional fields {sorted(keys)}")
            self.crossings = inertial.get("crossings", False)
            if type(self.crossings) is not bool:
                raise ValueError("use boolean inertial crossings")
            if "shape_slices" in inertial:
                self.shape_slices = inertial["shape_slices"]
                if not self.crossings or type(self.shape_slices) is not int or self.shape_slices<1:
                    raise ValueError("use positive integer shape_slices with crossings=True")
            if "feedback_step_s" in inertial:
                step = inertial["feedback_step_s"]
                if not self.crossings or type(step) not in (int, float) or not 0 < step < np.inf:
                    raise ValueError("use positive finite feedback_step_s with crossings=True")
                self.feedback_step = step
            if "feedback_change_K" in inertial:
                change = inertial["feedback_change_K"]
                if (not self.shape_slices or not self.feedback_step or type(change) not in (int, float)
                        or not 0 < change < np.inf):
                    raise ValueError("positive feedback_change_K needs feedback_step_s and shape_slices")
                self.feedback_change = change
            self.turns = inertial.get("turns", False)
            if type(self.turns) is not bool:
                raise ValueError("use boolean inertial turns")
            self.inertial = surface_contact._array(
                inertial.get("velocity_m_s", [0., 0., 0.]), (3,), "initial base velocity_m_s")
            self.substeps = inertial.get("substeps", 1)
            if type(self.substeps) is not int or self.substeps < 1:
                raise ValueError("give positive integer inertial substeps")
        from ._blade_sweep import sweep_group
        self.sweeps = {}
        for name, spec in (blade_sweeps or {}).items():
            if name not in self.beams or name not in (self.settings.get("blades") or {}):
                raise ValueError("blade_sweeps require an active retraced blade")
            self.sweeps[name] = sweep_group(self.settings["blades"][name], spec, surfaces)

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
        if opening_substeps is not None and (type(opening_substeps) is not int or opening_substeps < 1):
            raise ValueError("use a positive integer opening_substeps")
        if damping_fraction is not None and (type(damping_fraction) not in (float, int)
                                             or not 0 <= damping_fraction <= 1):
            raise ValueError("use damping_fraction in [0,1]")
        self.opening = opening_substeps
        self.damping = damping_fraction
        self.cells = np.asarray(s["tetrahedra"])
        self.mass = np.asarray([r[4]*materials[i]["rho_kg_m3"]
                                for r, i in zip(records, s["material_ids"], strict=True)])
        self.expansion = surface_contact._expansion(structure, records, x.size)
        self.elastic = np.stack([r[2] for r in records])
        thermal = _radiation.hold_ports(case["thermal"], stage)
        self.balance = surface_contact._thermal(structure, x, links=links, bonds=bonds, **thermal)[0]

    def grid(self, times, drive_times, base):
        if any(clock[-1] > times[-1] for clock, _, _ in self.heaters):
            raise ValueError("heater times_s extend beyond the mechanical pulse")
        clocks = [s.times for s in self.sweeps.values()]
        if any(clock[-1] != times[-1] for clock in clocks):
            raise ValueError("end blade times_s at the final pulse time")
        grid = np.unique(np.concatenate([times]+clocks+[clock for clock, _, _ in self.heaters]))
        if self.inertial is not None:
            # Exact primitives of the same linear acceleration used by the
            # relative equations. Query by time, independent of trial cuts.
            self.clock = drive_times
            self.base = base
            dt = np.diff(drive_times)[:, None]
            self.slope = np.diff(base, axis=0)/dt
            self.speed = self.inertial + np.vstack((np.zeros(3), np.cumsum(
                dt*(base[:-1]+base[1:])/2, axis=0)))
            self.position = np.vstack((np.zeros(3), np.cumsum(
                dt*(self.speed[:-1]+dt*(2*base[:-1]+base[1:])/6), axis=0)))
            if self.substeps > 1:
                fine = np.linspace(grid[:-1], grid[1:], self.substeps, endpoint=False)
                grid = np.r_[fine.T.ravel(), grid[-1]]
            if self.turns:
                # Velocity is quadratic per drive interval. Opposite turns can
                # hide between two positive endpoint speeds on the same axis.
                events = []
                for i, h in enumerate(np.diff(drive_times)):
                    for coeff in np.stack((self.speed[i], h*base[i], .5*h*h*self.slope[i])).T:
                        for root in np.polynomial.polynomial.polyroots(coeff):
                            if root.imag == 0 and 0 < root.real < 1:
                                events.append(drive_times[i]+root.real*h)
                # Preserve exact requested clock values for restart. Roots
                # coincident within rounding must not make a vanishing step.
                scale = 32*np.finfo(float).eps*drive_times[-1]
                added = []
                for t in sorted(events):
                    j = grid.searchsorted(t)
                    if (min(t-grid[j-1], grid[j]-t) > scale and
                            (not added or t-added[-1] > scale)):
                        added.append(t)
                grid = np.sort(np.r_[grid, added])
        return grid

    def feedback_cut(self, start, end, ledger):
        """Refine on optical path switches and optional nodal temperature changes."""
        if self.feedback_step is None or end-start <= self.feedback_step:
            return False

        if self.feedback_change is not None:
            change = np.max(np.abs(ledger["temperature_K"]-self.previous))
            if change > self.feedback_change:
                return True

        def path(hit):
            bounce = hit.get("secondary", {})
            return (hit["status"], hit.get("blade"), hit.get("triangle"),
                    bounce.get("blade"), bounce.get("triangle"))

        for beam in ledger["projections"].values():
            previous = None
            for sample in beam["samples"]:
                current = [path(hit) for hit in sample["hits"]]
                if previous is not None and previous != current:
                    return True
                previous = current
        return False

    def translation(self, t):
        j = max(0, self.clock.searchsorted(t)-1)
        h = t-self.clock[j]
        return self.position[j]+h*(self.speed[j]+h*(self.base[j]/2+h*self.slope[j]/6))

    def mechanics(self, temperature, links, dt):
        delta = temperature-self.initial
        core_delta = {s["tie"]: s["core_K"]-self.core_initial[s["tie"]]
                      for s in links.core_state(temperature, dt)}
        links.expand(delta, 0., core_delta=core_delta)
        force, strain = self.expansion(delta)
        correction = np.einsum("ijk,ik->ij", self.elastic, strain)
        return force, correction

    def update(self, t, dt, law, anchors, displacement, temperature, previous, velocity, drag,
               devices=None):
        pressure, shear, _, state, updated, _ = law
        slip = np.where(state == "slip", np.linalg.norm(updated-anchors, axis=1), 0.)
        work = self.area*np.linalg.norm(shear, axis=1)*slip
        details = {}
        if self.opening is not None:
            mask, stroke, energy = _opening_path(previous, law, anchors, self.area,
                                                  self.params, self.opening)
            slip[mask], work[mask] = stroke, energy
            details["opening_J"] = float(energy.sum())
        deposit = self.deposit @ work
        conductance = surface_contact._conductance(self.area, self.params, pressure, law[5])
        source = self.extra+deposit/dt
        if devices:
            loss = devices.loss(velocity, dt)
            nodal = devices.deposit @ loss
            source += nodal/dt
            details.update(dashpot_J=(np.asarray(devices.deposit.sum(axis=0)).ravel()*loss).tolist(),
                           dashpot_nodal_J=nodal.tolist())
        if self.damping is not None:
            heating = _drag_distribution(velocity, self.cells, self.mass, dt*drag*self.damping)
            if self.tie_mass.any():
                speed2 = np.sum(velocity.reshape(-1, 3)**2, axis=1)
                bearing = dt*drag*self.damping*self.tie_mass*speed2
                heating += bearing
                details["tie_damping_J"] = float(bearing.sum())
            source += heating/dt
            details.update(damping_J=float(heating.sum()), damping_nodal_J=heating.tolist())
        projections = {}
        if self.beams:
            from ._retrace import blade_power, secondary_power, project
            moved = self.start + displacement.reshape(-1, 3)
            if self.inertial is not None:
                shift = self.translation(t)
                if not self.crossings:
                    moved += shift
                details["base_translation_m"] = shift.tolist()
            settings = self.settings
            for name, (faces, calc) in self.beams.items():
                blade = (settings.get("blades") or {}).get(name)
                if self.crossings:
                    from ._blade_sweep import inertial_sweep, predicted_sweep
                    run, options = inertial_sweep, {}
                    if self.shape_slices:
                        run = predicted_sweep
                        options = dict(previous=previous, mean_velocity=velocity, slices=self.shape_slices)
                        if self.feedback_change is not None:
                            options["initial_K"] = self.previous
                    power, projections[name] = run(
                        t, dt, self.xyz, moved, temperature, self.stage, name, faces,
                        np.asarray(settings["directions"][name]), calc, settings["upstream_m"],
                        settings.get("absorption") or {}, settings.get("stacks") or {},
                        blade, self.surfaces, self.translation, self.sweeps.get(name), **options)
                    source += power
                    continue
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
                    if isinstance(blade, list):
                        projections[name]["secondary_J"] = secondary_power(hits)*dt
        increments = []
        for clock, power, unit in self.heaters:
            # Right endpoint of the accepted interval. Off outside the schedule.
            j = clock.searchsorted(t)-1
            watts = float(power[j]) if 0 <= j < len(power) else 0.
            source += watts*unit
            increments.append(watts)
        all_k = np.r_[conductance, [k for _, k in self.straps]]
        target, fields = self.balance(self.G, self.baths, all_k,
                                      source, self.previous, dt, interval=self.interval, fluid=self.fluid,
                                      displacement=self.preload+displacement.ravel())
        fields.update(**details, heater_increment_W=increments, friction_J=float(work.sum()), friction_nodal_J=deposit.tolist(),
                      slip_m=slip.tolist(), conductance_W_K=conductance.tolist())
        if self.straps:
            flow = fields["heat_out_W"]
            fields["strap_J"] = [dt*w for w in flow[len(conductance):]]
            del flow[len(conductance):]
        if projections:
            fields["projections"] = projections
        return target, fields


def _opening_path(previous, law, anchors, area, params, subdivisions):
    """Subcycle the shrinking Coulomb disc up to separation only."""
    old_gap = np.asarray(previous["effective_gap_m"])
    gap = law[-1]
    mask = (old_gap < 0) & (gap >= 0)
    kt, mu = params[1:3, mask]
    limit = mu*np.asarray(previous["pressure_Pa"])[mask]
    shear = np.asarray(previous["shear_Pa"])[mask]
    # On the open branch the returned anchor is the final tangential
    # position. Reconstruct the starting one from elastic shear.
    start = anchors[mask]-shear/kt[:, None]
    fraction = old_gap[mask]/(old_gap[mask]-gap[mask])
    increment = (law[4][mask]-start)*(fraction/subdivisions)[:, None]
    slip = np.zeros_like(limit)
    work = np.zeros_like(limit)
    for j in range(subdivisions):
        trial = shear-kt[:, None]*increment
        size = np.linalg.norm(trial, axis=1)
        radius = limit*(1-(j+1)/subdivisions)
        ds = np.maximum(size-radius, 0.)/kt
        slip += ds
        work += ds*(radius+.5*limit/subdivisions)
        shear = trial*np.minimum(1., radius/np.where(size > 0, size, 1.))[:, None]
    return mask, slip, work*area[mask]


def _drag_distribution(velocity, cells, mass, factor):
    """Exact P1 integral of N_i rho |v|² via cubic barycentric moments."""
    v = velocity.reshape(-1, 3)[cells]
    squares = np.sum(v*v, axis=2)
    weighted = np.sum((v+v.sum(axis=1, keepdims=True))**2, axis=2)
    values = (weighted+squares+squares.sum(axis=1, keepdims=True))*mass[:, None]/120
    return np.bincount(cells.ravel(), weights=values.ravel()*factor, minlength=velocity.size//3)
