"""Slow thermal envelopes for independent harmonic drives."""
import numpy as np
from scipy.sparse import csr_matrix, diags, vstack

from . import surface_contact
from ._axial_ties import Ties
from . import _radiation
from ._mount_heat import PulseHeat, _drag_distribution
from ._mount_transient import _Dashpots, coefficient
from .import_contact import _weights


class Losses:
    def __init__(self, x, surfaces, B, G, area, normal, closed, index, patches,
                 *, dashpots=(), supports=(), contact=None, temperature=None, thermal=False):
        self.groups = {}
        traces, rates, deposits = [], [], []

        def add(key, trace, c, deposit):
            start = len(rates)
            traces.append(trace)
            rates.extend(c)
            deposits.append(deposit.T)
            self.groups[key] = slice(start, len(rates))

        def face(name):
            w = np.zeros(len(x))
            if tuple(name) not in surfaces:
                raise ValueError("select a named damping face")
            ids, weights = _weights(x, surfaces[tuple(name)])
            np.add.at(w, ids, weights)
            return w

        if not isinstance(dashpots, (list, tuple)):
            raise ValueError("give a list of dashpots")
        if dashpots:
            d = _Dashpots(dashpots, x, surfaces, thermal, temperature)
            add("dashpot", d.trace, d.c, d.deposit)
        for i, spec in enumerate(supports):
            if set(spec)-{"heat_fraction"} != {"face", "axis", "damping_N_s_m"}:
                raise ValueError("give support face, axis, damping_N_s_m and optional heat_fraction")
            w = face(spec["face"])
            axis = surface_contact._array(spec["axis"], (3,), "support axis")
            f = spec.get("heat_fraction", 0.)
            if (abs(np.linalg.norm(axis)-1) > 1e-10 or type(f) not in (int, float)
                    or not 0 <= f <= 1 or (f and not thermal)):
                raise ValueError("use unit support axis and heat_fraction in [0,1] with heat")
            c = coefficient(spec["damping_N_s_m"], None if temperature is None else w @ temperature)
            add(f"support_{i}", csr_matrix(np.outer(w, axis).reshape(1, -1)), [c],
                csr_matrix((w*f)[:, None]))
        if contact is not None:
            if len(contact) != len(patches):
                raise ValueError("give contact_N_s_m3 per patch")
            local = None if temperature is None else abs(G) @ temperature / np.asarray(abs(G).sum(1)).ravel()
            c = np.zeros(len(area))
            for i, law in enumerate(contact):
                mask = index == i
                c[mask] = coefficient(law, None if local is None else local[mask])
            projection = csr_matrix((normal.ravel(), (np.repeat(np.arange(len(area)), 3),
                                    np.arange(normal.size))), shape=(len(area), normal.size))
            # A rigid opposing wall receives the missing half outside the model.
            add("contact", projection @ B, c*area*closed, abs(G).T*.5)
        self.c = np.asarray(rates)
        self.trace = vstack(traces, format="csr")
        self.deposit = vstack(deposits, format="csr").T
        self.matrix = self.trace.T @ diags(self.c) @ self.trace

    def fields(self, velocity, parts, ledger, extra):
        speeds = self.trace @ velocity
        losses = .5*self.c*abs(speeds)**2
        for key, ids in self.groups.items():
            extra.update(**parts(key+"_speed", "m_s", speeds[ids]),
                         **parts(key+"_force_on_a", "N", -self.c[ids]*speeds[ids]))
            extra[key+"_loss_W"] = losses[ids].tolist()
            ledger[key+"_loss"] = float(losses[ids].sum())
        return self.deposit @ losses


def _equilibrate(case, stage, previous, source, dt, friction_heat_to_faces, slip_rule):
    # Reuse the static solver's material anchors, cumulative work and core
    # restart, with a local one-step clock and the original stage loads.
    inputs = {k: case[k] for k in ("structure", "patches", "ties", "foundations",
                                    "joints", "relaxation") if k in case}
    thermal = dict(_radiation.hold_ports(case["thermal"], stage), times_s=[0., float(dt)])
    held = dict(case["steps"][stage], extra_power_W=source.tolist())
    return surface_contact._advance(**inputs, thermal=thermal, steps=[held], slip_rule=slip_rule,
                                    friction_heat_to_faces=friction_heat_to_faces, restart=previous)["history"][0]


def _cycle_motion(sample, frame):
    if sample["drive_Hz"] <= 0:
        raise ValueError("cycle_samples requires positive drive_Hz")
    if frame == "base":
        return np.asarray(sample["relative_real_m"])+1j*np.asarray(sample["relative_imag_m"])
    acceleration = (np.asarray(sample["absolute_accel_real_m_s2"])
                    + 1j*np.asarray(sample["absolute_accel_imag_m_s2"]))
    return -acceleration/(2*np.pi*sample["drive_Hz"])**2


def _tracked(case, heat, previous, source, dt, friction_heat_to_faces, applied,
             sample, cycle_samples, cycle_frame, slip_rule):
    """Recompute the same slow step until every beam agrees with the applied map."""
    from ._retrace import project

    settings = heat.settings
    motion = _cycle_motion(sample, cycle_frame) if cycle_samples else None
    residuals = []
    for _ in range(settings.get("max_iterations", 20)):
        power = heat.extra + source + sum(applied.values())
        end = _equilibrate(case, heat.stage, previous, power, dt, friction_heat_to_faces, slip_rule)
        moved = np.asarray(end["structure"]["deformed_m"])
        temperature = np.asarray(end["temperature_K"])
        projections = {}
        for name, (faces, calc) in heat.beams.items():
            def trace(nodes):
                return project(
                    heat.xyz, nodes, temperature, heat.stage, name, faces,
                    np.asarray(settings["directions"][name]), calc, settings["upstream_m"],
                    settings.get("absorption") or {}, settings.get("stacks") or {},
                    (settings.get("blades") or {}).get(name), heat.surfaces)

            if motion is None:
                target, hits = trace(moved)
                details = dict(hits=hits)
            else:
                phases = []
                target = np.zeros(len(moved))
                for angle in 2*np.pi*np.arange(cycle_samples)/cycle_samples:
                    power, hits = trace(moved+(np.exp(1j*angle)*motion).real)
                    target += power/cycle_samples
                    phases.append(dict(phase_rad=float(angle), nodal_W=power.tolist(), hits=hits))
                details = dict(cycle_frame=cycle_frame, phases=phases)
            difference = target-applied[name]
            projections[name] = dict(**details, applied_W=applied[name].tolist(),
                                     target_W=target.tolist(), absorbed_J=float(dt*applied[name].sum()),
                                     residual_W=float(np.abs(difference).sum()))
            applied[name] += settings.get("relaxation", 1.)*difference
        residuals.append(max(p["residual_W"] for p in projections.values()))
        report = dict(maximum_l1_W=residuals, projections=projections)
        if residuals[-1] <= settings["tolerance_W"]:
            return end, report
    return None, report


def advance(case, stage, row, x, index, area, params, baths, G, surfaces, bonds, response,
            refresh, *, times_s, mass_fraction=0., rebalance=False, friction_heat_to_faces=None,
            retrace=False, cycle_samples=None, cycle_frame="base", slip_rule="endpoint"):
    if type(rebalance) is not bool:
        raise ValueError("use boolean rebalance")
    if friction_heat_to_faces is not None and not rebalance:
        raise ValueError("slow friction_heat_to_faces requires rebalance")
    if slip_rule not in ("endpoint", "release") or (
            slip_rule == "release" and friction_heat_to_faces is None):
        raise ValueError("choose endpoint or release with friction_heat_to_faces")
    if type(retrace) is not bool or (retrace and not rebalance):
        raise ValueError("use boolean retrace with rebalance")
    if cycle_samples is not None and (not retrace or type(cycle_samples) is not int or cycle_samples < 3):
        raise ValueError("cycle_samples requires retrace and an integer count of at least three")
    if cycle_frame not in ("base", "inertial") or (cycle_frame != "base" and cycle_samples is None):
        raise ValueError("cycle_frame must be base or inertial with cycle_samples")
    s = case["structure"]
    links = Ties(x, s["tetrahedra"], case.get("ties", []), True)
    heat = PulseHeat(case, stage, row, x, links, index, area, params, baths, G, surfaces,
                     friction_heat_to_faces=([0.]*len(case["patches"]) if friction_heat_to_faces is None
                                             else friction_heat_to_faces), bonds=bonds,
                     damping_fraction=mass_fraction, retrace=retrace)
    if retrace:
        applied = {p["beam"]: np.array(p["applied_W"])
                   for p in case["metadata"]["retrace"]["projections"] if p["stage"] == stage}
    times = surface_contact._array(times_s, (len(times_s),), "times_s")
    if len(times) < 2 or times[0] != 0 or np.any(np.diff(times) <= 0):
        raise ValueError("increase heat times_s from zero")
    conductance = surface_contact._conductance(area, params, np.asarray(row["pressure_Pa"]),
                                               row["effective_gap_m"])
    history = []
    equilibrium = row
    for t, dt in zip(times[1:], np.diff(times), strict=True):
        if rebalance and history:
            drive = refresh(equilibrium)
            if isinstance(drive, dict):
                status = drive.get("stability", {}).get("status", "blocked")
                return dict(status=status, history=history, blocked=drive)
        else:
            drive = response(heat.previous)
        sample, velocity, devices, drag = drive
        if sample["branch"] != "within":
            return dict(status=sample["branch"], history=history, blocked=sample)
        factor = .5*drag*mass_fraction
        source = sum(_drag_distribution(v, heat.cells, heat.mass, factor)
                     for v in (velocity.real, velocity.imag))
        bearing = factor*links.mass*np.sum(abs(velocity.reshape(-1, 3))**2, axis=1)
        source += bearing
        mass = float(source.sum())
        source += devices
        if rebalance:
            if retrace:
                end, tracking = _tracked(case, heat, equilibrium, source, dt, friction_heat_to_faces,
                                         applied, sample, cycle_samples, cycle_frame, slip_rule)
                if end is None:
                    return dict(status="unresolved", history=history,
                                blocked=dict(time_s=float(t), retrace=tracking))
                equilibrium = end
            else:
                equilibrium = _equilibrate(case, stage, equilibrium, heat.extra+source, dt,
                                           friction_heat_to_faces, slip_rule)
            equilibrium["time_s"] = float(row["time_s"]+t)
            fields = {k: equilibrium[k] for k in (
                "temperature_K", "input_W", "heat_out_W", "sink_W", "balance_W",
                "residual_W", "input_J", "rejected_J", "stored_J", "imbalance_J",
                "conductance_W_K", "mismatch_K")}
            fields["equilibrium"] = equilibrium
            if retrace:
                fields["retrace"] = tracking
            if friction_heat_to_faces is not None:
                if slip_rule == "release":
                    opened = np.asarray(equilibrium["state"]) == "open"
                    fields["opening_J"] = float(sum(np.asarray(equilibrium["slip_work_J"])[opened].tolist()))
                fields.update(friction_J=float(sum(equilibrium["slip_work_J"])),
                              friction_nodal_J=(dt*np.asarray(equilibrium["friction_nodal_W"])).tolist(),
                              friction_external_J=float(dt*equilibrium["friction_external_W"]))
        else:
            temp, fields = heat.balance(G, baths, conductance, heat.extra+source, heat.previous,
                                        dt, displacement=heat.preload)
            links.commit(fields.get("tie_cores", []))
            heat.previous = temp
        history.append(dict(time_s=float(t), response=sample, mass_heat_W=mass,
                            tie_heat_W=float(bearing.sum()), device_heat_W=float(devices.sum()),
                            nodal_W=source.tolist(), deposited_J=float(source.sum()*dt), **fields))
    return dict(status="complete", history=history)
