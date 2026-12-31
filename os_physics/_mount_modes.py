"""Small increments on a frozen tagged contact equilibrium."""
import numpy as np
from scipy.linalg import eigh
from scipy.sparse import diags, eye, kron

from . import _sparse, solid, solid_modes, surface_contact
from ._axial_ties import Ties
from ._mount_drive import BaseDrive


def _initial_stress(x, cells, stress):
    """P1 initial-stress tangent, with frozen physical shear stresses."""
    xyz = x[np.asarray(cells)]
    edges = xyz[:, 1:] - xyz[:, :1]
    gradients = np.linalg.inv(edges).transpose(0, 2, 1)
    gradients = np.concatenate((-gradients.sum(axis=1, keepdims=True), gradients), axis=1)
    sigma = np.asarray(stress)[:, [[0, 3, 5], [3, 1, 4], [5, 4, 2]]]
    volume = np.abs(np.linalg.det(edges))/6
    blocks = volume[:, None, None]*(gradients @ sigma @ gradients.transpose(0, 2, 1))
    return kron(_sparse.matrix(cells, blocks, len(x)), eye(3), format="csr")


def solve(case, result, surfaces, restraints, *, stage, count=None, harmonic=None,
          transient=None, geometric_stiffness=False, storage=None):
    return _solve(case, result["history"], surfaces, restraints, stage, count, harmonic,
                  transient, geometric_stiffness, storage=storage)


def _solve(case, history, surfaces, restraints, stage, count, harmonic, transient,
           geometric_stiffness, capture_hz=None, storage=None):
    if type(geometric_stiffness) is not bool:
        raise ValueError("use boolean geometric_stiffness")
    if type(stage) is not int or not 0 <= stage < len(history):
        raise ValueError("choose a zero-based vibration stage in the equilibrium history")
    row = history[stage]
    relaxed = case
    if storage is not None:
        from ._mount_storage import resolve
        if transient is not None and storage.get("joint_scale") is not None:
            raise ValueError("joint_scale requires modes or harmonic drive")
        if transient is not None and any(k in transient for k in ("heat", "stop_s", "resume")):
            raise ValueError("use frozen thermal state and uninterrupted transient with storage")
        heat = (harmonic or {}).get("heat")
        if heat is not None and not heat.get("rebalance"):
            raise ValueError("storage requires harmonic heat rebalance")
        case, storage_state = resolve(relaxed, row, **storage)
    s = case["structure"]
    x = np.asarray(s["nodes_m"])
    cells = s["tetrahedra"]
    materials = [dict(m) for m in s["materials"]]
    for m in materials:
        solid._expansion(m)
    K, M, mass = solid_modes._assemble(x, cells, materials, s["material_ids"])
    K, bonds = surface_contact._bonded_stiffness(
        K, x, s, case.get("joints", ()), case.get("thermal"))
    if geometric_stiffness:
        K += _initial_stress(x, cells, row["structure"]["stress_Pa"])
    free = np.setdiff1d(np.arange(x.size), s["fixed"]).astype(int)
    if (not len(free) or (count is None and (transient is None or harmonic is not None))
            or (count is not None and (type(count) is not int or not 1 <= count <= len(free)))):
        raise ValueError("use a positive vibration count up to the free DOF count")
    springs = None
    if "foundations" in case:
        springs = solid._foundation(x, np.asarray(cells), None, case["foundations"], x.size)
        K += springs
    coupled = "thermal" in case
    index, area, normal, params, baths, G, _, _ = surface_contact._interfaces(
        x, cells, case["patches"], coupled, s["frame"])
    kn, kt, mu = params[:3]
    gap = np.asarray(row["effective_gap_m"])
    shear = np.asarray(row["shear_Pa"])
    margin = mu*row["pressure_Pa"]-np.linalg.norm(shear, axis=1)
    closed = gap < 0
    friction = closed & (mu > 0)
    limiting = friction & ((np.asarray(row["state"]) == "slip") | (margin <= 0))
    ties = case.get("ties", [])
    links = Ties(x, cells, ties, coupled)
    if links.mass.any():
        M = M + diags(np.repeat(links.mass, 3))
        mass += float(links.mass.sum())
    extension = np.asarray(case["steps"][stage].get("shortening_m", [0.]*len(ties))) + np.array([
        t["separation_change_m"]-t.get("expansion_m", 0.) for t in row["structure"].get("ties", [])])
    blocked = dict(touch_samples=np.flatnonzero(gap == 0).tolist(),
                   friction_limit_samples=np.flatnonzero(limiting).tolist(),
                   zero_extension_ties=np.flatnonzero(extension == 0).tolist())
    reference = np.ravel(row["structure"]["displacement_m"])
    if links.guides:
        blocked["radial_touch"] = [k for k, g in links.guides.items()
                                   if g.report(reference)["margin_m"] == 0]
    report = dict(stage=stage, frame=s["frame"], mass_kg=mass, blocked=blocked,
                  closed=closed.tolist(), sticking=(friction & ~limiting).tolist(),
                  friction_margin_Pa=margin.tolist(), tie_extension_m=extension.tolist(),
                  linearizable=not any(blocked.values()))
    if storage is not None:
        report["storage"] = storage_state
    if links.mass.any():
        report.update(tie_mass_kg=float(links.mass.sum()), tie_nodal_mass_kg=links.mass.tolist())
    if geometric_stiffness:
        report.update(geometric_stiffness=True,
                      stability=dict(status="blocked" if not report["linearizable"] else "not_requested"))
    B = kron(G, eye(3), format="csr")
    if transient is not None:
        from ._mount_transient import integrate
        from ._mount_events import locate
        pulse = dict(transient)
        stop = pulse.pop("stop_s", None)
        resume = pulse.pop("resume", None)
        checkpoint = None
        if stop is not None or resume is not None:
            from ._mount_transient import PulseCheckpoint
            checkpoint = PulseCheckpoint(case, stage, pulse, geometric_stiffness, stop, resume)
        coupling = None
        if "heat" in pulse:
            from ._mount_heat import PulseHeat
            coupling = PulseHeat(case, stage, row, x, links, index, area, params,
                                 baths, G, surfaces, bonds=bonds, **pulse.pop("heat"))
        refresh = pulse.pop("update_geometric", False)
        if type(refresh) is not bool or (refresh and not geometric_stiffness):
            raise ValueError("boolean update_geometric requires geometric_stiffness")
        update = None
        if refresh:
            from ._base_stress import CellStress
            stress = CellStress(dict(s, materials=materials), list(range(len(cells))))
            report["update_geometric"] = True

            def update(u, sample):
                increment, _ = stress._fields(u)
                return K + _initial_stress(x, cells, increment-sample.get("_thermal_correction", 0.))
        report["thermal_feedback"] = coupling is not None
        report["transient"] = integrate(x, surfaces, restraints, K, M, free, springs, B, area, normal,
                                         params, links, extension, row, coupling, update,
                                         checkpoint=checkpoint, **pulse)
        if checkpoint is not None and checkpoint.saved is not None:
            report["checkpoint"] = checkpoint.saved
        recover(s, materials, row["structure"], report["transient"])
        if bonds:
            initial = np.ravel(row["structure"]["displacement_m"])
            for sample in report["transient"]:
                sample["joints"] = surface_contact._bonded_fields(
                    bonds, initial+np.ravel(sample["relative_m"]),
                    sample.get("temperature_K", row["temperature_K"]))
        report.update(equilibrium_time_s=row.get("time_s"), geometric_stiffness=geometric_stiffness)
        report["events"] = locate(report["transient"], B, normal, links)
        report["sampled"] = _summary(report["transient"])
        if pulse.get("event_step_s") is not None:
            rows = report["transient"]
            transitions = []
            for i in report["sampled"]["changed_indices"]:
                left, right = rows[i-1:i+1]
                for index in right["changed_samples"]:
                    transitions.append(dict(
                        interval=i-1, bracket_s=[left["time_s"], right["time_s"]],
                        kind="contact", index=index, before=left["state"][index],
                        after=right["state"][index]))
                for index in right["changed_ties"]:
                    transitions.append(dict(
                        interval=i-1, bracket_s=[left["time_s"], right["time_s"]],
                        kind="tie", index=index,
                        before="taut" if left["tie_tension_N"][index] > 0 else "slack",
                        after="taut" if right["tie_tension_N"][index] > 0 else "slack"))
            for event in report["events"]:
                if event["kind"] == "radial":
                    j = event["interval"]
                    on = event["transition"] == "engage"
                    transitions.append(dict(interval=j, kind="radial", index=event["index"],
                                            bracket_s=[rows[j]["time_s"], rows[j+1]["time_s"]],
                                            before="clear" if on else "engaged",
                                            after="engaged" if on else "clear"))
            transitions.sort(key=lambda item: item["interval"])
            report["reintegration"] = dict(event_step_s=pulse["event_step_s"],
                                           transitions=transitions, accepted_steps=len(rows)-1)
        from math import fsum
        if pulse.get("dashpots"):
            report["dashpot_loss_J"] = [
                fsum(sample["dashpot_loss_J"][j] for sample in report["transient"])
                for j in range(len(pulse["dashpots"]))]
        if coupling is not None:
            rows = report["transient"]
            ledger = [sample["heat"] for sample in rows[1:]]
            totals = {key: fsum(step[key] for step in ledger) for key in
                      ("input_J", "friction_J", "stored_J", "rejected_J", "imbalance_J")}
            totals["heater_increment_J"] = [
                fsum(step["heater_increment_W"][j]*(b["time_s"]-a["time_s"])
                     for step, a, b in zip(ledger, rows, rows[1:]))
                for j in range(len(coupling.heaters))]
            for key in ("opening_J", "damping_J"):
                if key in ledger[0]:
                    totals[key] = fsum(step[key] for step in ledger)
            if pulse.get("dashpots"):
                totals["dashpot_J"] = [fsum(step["dashpot_J"][j] for step in ledger)
                                       for j in range(len(pulse["dashpots"]))]
            if coupling.straps:
                totals["strap_J"] = [fsum(step["strap_J"][j] for step in ledger)
                                     for j in range(len(coupling.straps))]
            if coupling.crossings:
                totals["missed_reference_J"] = {
                    name: fsum(step["projections"][name]["missed_reference_J"] for step in ledger)
                    for name in coupling.beams}
            if coupling.sweeps:
                for key in ("intercepted_J", "reflected_blade_J"):
                    totals[key] = {name: fsum(step["projections"][name][key] for step in ledger)
                                   for name in coupling.sweeps}
            if coupling.beams:
                totals["absorbed_J"] = {name: fsum(step["projections"][name]["absorbed_J"]
                                                     for step in ledger) for name in coupling.beams}
                blades = {name: fsum(step["projections"][name]["blade_J"] for step in ledger)
                          for name in coupling.beams if "blade_J" in ledger[0]["projections"][name]}
                if blades:
                    totals["blade_J"] = blades
                    secondary = {name: fsum(step["projections"][name]["secondary_J"] for step in ledger)
                                 for name in blades if "secondary_J" in ledger[0]["projections"][name]}
                    if secondary:
                        totals["secondary_J"] = secondary
            report["pulse_heat"] = totals
            if coupling.feedback_step is not None:
                report["optical_feedback"] = _feedback(coupling, rows)
    if not report["linearizable"] or count is None:
        return report

    # A frictionless patch never supplies incremental shear stiffness, even
    # when its zero shear trial was classified as sticking in equilibrium.
    nn = normal[:, :, None]*normal[:, None, :]
    tangent = (kn*closed)[:, None, None]*nn + (kt*friction)[:, None, None]*(np.eye(3)-nn)
    ids = np.arange(B.shape[0]).reshape(-1, 3)
    D = _sparse.matrix(ids, area[:, None, None]*tangent, B.shape[0])
    K += B.T @ D @ B
    if ties:
        K += links.B.T @ diags(links.k*(extension > 0)) @ links.B
    for guide in links.guides.values():
        K += guide.tangent(reference)
    w2, modes = eigh(K[free][:, free].toarray(), M[free][:, free].toarray())
    if geometric_stiffness:
        # Compare to a backward-error scale of the mass-normalized spectrum.
        scale = len(w2)*np.finfo(float).eps*np.max(abs(w2))
        status = "unstable" if w2[0] < -scale else "unresolved" if w2[0] <= scale else "stable"
        weakest = np.zeros(x.size)
        weakest[free] = modes[:, 0]
        report["stability"] = dict(
            status=status, minimum_omega2_s2=float(w2[0]), resolution_s2=float(scale),
            negative_modes=int(np.sum(w2 < -scale)),
            near_zero_modes=int(np.sum(abs(w2) <= scale)),
            mass_normalized_direction=weakest.reshape(-1, 3).tolist())
        if status != "stable":
            return report
    if w2[0] <= 0:
        raise ValueError("check support stiffness and constraints for nonpositive vibration modes")
    solid_modes._check_count(count, w2)
    phi = np.zeros((x.size, count))
    phi[free] = modes[:, :count]
    residual = K @ phi - (M @ phi)*w2[:count]
    report.update(frequency_Hz=(np.sqrt(w2[:count])/(2*np.pi)).tolist(),
                  mass_normalized_modes=phi.T.reshape(count, -1, 3).tolist(),
                  max_free_residual=np.max(abs(residual[free]), axis=0).tolist())
    if harmonic is not None:
        def assess(u, w, devices):
            jump = (B @ u).reshape(-1, 3)
            dg = np.sum(normal*jump, axis=1)
            dp = -closed.astype(float)*kn*dg
            if devices and "contact" in devices.groups:
                dp -= 1j*w*devices.c[devices.groups["contact"]]*dg/area
            ds = -(friction*kt)[:, None]*(jump-dg[:, None]*normal)
            dl = links.B @ u
            # The complex vector norm bounds the norm of its real part at
            # every phase. Pressure and elongation are scalar sinusoids.
            lower = margin-mu*abs(dp)-np.linalg.norm(ds, axis=1)
            touching = np.flatnonzero((abs(dg) >= abs(gap)) |
                                      (closed & (abs(dp) >= row["pressure_Pa"]))).tolist()
            switching = np.flatnonzero(abs(dl) >= abs(extension)).tolist()
            # Explicit witnesses at both quadratures (sufficient, not exhaustive).
            violation = np.zeros_like(friction)
            for phase in (1, -1, 1j, -1j):
                limit = mu*(row["pressure_Pa"]+(phase*dp).real)
                trial = np.linalg.norm(shear+(phase*ds).real, axis=1)
                violation |= friction & (trial >= limit)
            sliding = np.flatnonzero(violation).tolist()
            uncertain = np.flatnonzero(friction & ~violation & (lower <= 0)).tolist()
            risk = [k for k, g in links.guides.items()
                    if np.linalg.norm(g.G @ u) >= abs(g.report(reference)["margin_m"])]
            status = ("switch" if touching or switching or sliding else
                      "unresolved" if uncertain or risk else "within")
            return dict(branch=status, radial_risk=risk, contact_switch_samples=touching,
                        tie_switch_indices=switching, friction_limit_samples=sliding,
                        friction_risk_samples=uncertain,
                        friction_margin_lower_Pa=lower.tolist(),
                        **_parts("tie_tension", "N", links.k*(extension > 0)*dl),
                        **_parts("pressure", "Pa", dp), **_parts("shear", "Pa", ds))

        excitation = dict(harmonic)
        stress_cells = excitation.pop("stress_cells", None)
        from ._harmonic_heat import Losses, advance, coefficient
        heat = excitation.pop("heat", None)
        options = {key: excitation.pop(key) for key in ("dashpots", "supports") if key in excitation}
        if "contact_N_s_m3" in excitation:
            options["contact"] = excitation.pop("contact_N_s_m3")
        drag = excitation.pop("mass_per_s")

        def run(temperature, frequency=None):
            devices = None
            if options.get("dashpots") or options.get("supports") or options.get("contact") is not None:
                devices = Losses(x, surfaces, B, G, area, normal, closed, index,
                                 case["patches"], temperature=temperature,
                                 thermal=heat is not None, **options)
            rate = coefficient(drag, None if temperature is None else np.mean(temperature))
            inputs = excitation if frequency is None else dict(excitation, drive_Hz=[frequency])
            result = _response(x, surfaces, restraints, M, K, free, springs, modes, w2,
                               assess, devices=devices, mass_per_s=float(rate),
                               capture=frequency is not None, **inputs)
            if storage is not None and frequency is not None:
                result[0].update(storage=storage_state, frequency_Hz=report["frequency_Hz"])
            if stress_cells is not None and (frequency is None or (heat or {}).get("rebalance")):
                from ._base_stress import mount_stress
                responses = result["responses"] if frequency is None else [result[0]]
                mount_stress(dict(s, materials=materials), stress_cells,
                             row["structure"]["stress_Pa"], responses)
            return result

        # A slow envelope may request just one updated drive. Do not start
        # another envelope or repeat the original transient in that case.
        if capture_hz is not None:
            return run(row["temperature_K"], capture_hz)

        def refresh(equilibrium, hz):
            return _solve(relaxed, history[:stage]+[equilibrium], surfaces, restraints,
                          stage, count, harmonic, None, geometric_stiffness, hz, storage)

        report["harmonic"] = run(row.get("temperature_K"))
        if heat is not None:
            for sample in report["harmonic"]["responses"]:
                hz = sample["drive_Hz"]
                sample["heat"] = advance(relaxed, stage, row, x, index, area, params, baths, G,
                                         surfaces, bonds, lambda temp: run(temp, hz),
                                         lambda state: refresh(state, hz), **heat)
    return report


def _parts(field, unit, values):
    return {f"{field}_real_{unit}": values.real.tolist(),
            f"{field}_imag_{unit}": values.imag.tolist()}


def _response(x, surfaces, restraints, M, K, free, springs, modes, w2, assess, *,
              drive_Hz, mass_per_s, loads=(), base_m_s2=(0., 0., 0.), base_imag_m_s2=None,
              base_rotation=None, accelerometers=None, inertial_observations=False,
              devices=None, capture=False, moves=(), moves_imag=(), loads_imag=()):
    from .import_contact import _step

    freq, base = solid_modes._harmonic_drive(drive_Hz, base_m_s2, base_imag_m_s2)
    if type(mass_per_s) not in (int, float) or not 0 <= mass_per_s < np.inf:
        raise ValueError("provide finite nonnegative mass_per_s")
    prescribed = np.zeros(x.size, complex)
    force = np.zeros_like(x, dtype=complex)
    for phase, movement, load in ((1, moves, loads), (1j, moves_imag, loads_imag)):
        step = _step(x, restraints, surfaces, moves=movement, loads=load)
        force += phase*np.asarray(step["loads_N"])
        for dof, value in step["prescribed_m"]:
            prescribed[dof] += phase*value
    if (freq == 0).any() and (force.imag.any() or prescribed.imag.any()):
        raise ValueError("imaginary loads and motions require positive drive_Hz")
    motion = BaseDrive(x, surfaces, base_rotation, accelerometers, frequencies=freq)
    pivot_acceleration = base
    if inertial_observations and (freq == 0).any():
        raise ValueError("inertial_observations requires positive drive_Hz")
    base = motion.field(base)
    inertia = -M @ base.ravel()
    drive = force.ravel()+inertia
    fixed_drive = modes.T @ drive[free]
    if devices:
        # The trace of each complete free mode on the two attachment faces.
        projection = devices.trace[:, free] @ modes
        damping = projection.T @ (devices.c[:, None]*projection)
    responses = []
    for hz in freq:
        w = 2*np.pi*hz
        resonant = np.isclose(w2, w*w, atol=0, rtol=1e-12)
        if not mass_per_s and resonant.any():
            # Every direction of a repeated resonant eigenspace needs dissipation.
            if devices is None or np.linalg.matrix_rank(
                    projection[devices.c > 0][:, resonant], tol=np.linalg.norm(projection)*1e-12) < resonant.sum():
                raise ValueError("undamped resonance, change drive_Hz or supply mass_per_s")
        factor = -w*w+1j*w*mass_per_s

        def dynamic(u):
            f = K @ u + factor*(M @ u)
            if devices:
                f += (1j*w)*(devices.matrix @ u)
            return f

        generalized = fixed_drive
        if moves or moves_imag:
            generalized = modes.T @ (drive-dynamic(prescribed))[free]
        u = prescribed.copy()
        if devices and w:
            coupled = np.diag(w2+factor)+1j*w*damping
            u[free] = modes @ np.linalg.solve(coupled, generalized)
        else:
            u[free] = modes @ (generalized/(w2+factor))
        residual = dynamic(u) - drive
        error = float(np.max(abs(residual[free])))
        residual[free] = 0.
        foundation = -(springs @ u) if springs is not None else np.zeros_like(u)
        extra = {}
        if capture or devices or moves or moves_imag or loads_imag or base_rotation:
            velocity = 1j*w*u

            def power(f):
                return float(.5*np.vdot(velocity, f).real)

            ledger = dict(loads=power(force.ravel()), base=power(inertia),
                          supports=power(residual), mass_loss=power(mass_per_s*(M @ velocity)))
            deposit = np.zeros(len(x))
            if devices:
                deposit = devices.fields(velocity, _parts, ledger, extra)
            ledger["imbalance"] = (ledger["loads"]+ledger["base"]+ledger["supports"]
                                   -sum(p for k, p in ledger.items() if k.endswith("_loss")))
            extra["mean_power_W"] = ledger
        if inertial_observations:
            theta = np.zeros(3) if motion.alpha is None else -motion.alpha/(w*w)
            shift = -pivot_acceleration/(w*w)
            if motion.alpha is not None:
                shift = shift - np.cross(theta, motion.origin)
            extra["base_pose"] = dict(**_parts("rotation", "rad", theta),
                                      **_parts("translation", "m", shift))
        absolute = base-w*w*u.reshape(-1, 3)
        responses.append(dict(
            drive_Hz=float(hz), max_free_residual_N=error,
            **_parts("relative", "m", u.reshape(-1, 3)),
            **_parts("absolute_accel", "m_s2", absolute),
            **motion.readings(base, absolute),
            **_parts("reaction", "N", residual.reshape(-1, 3)),
            **_parts("foundation", "N", foundation.reshape(-1, 3)),
            **_parts("drag", "N", (-1j*w*mass_per_s*(M @ u)).reshape(-1, 3)),
            **extra, **assess(u, w, devices)))
    if capture:
        responses[0]["mass_per_s"] = mass_per_s
        if devices:
            responses[0]["damping_N_s_m"] = devices.c.tolist()
        return responses[0], velocity, deposit, mass_per_s
    report = dict(loads_N=force.real.tolist(), responses=responses)
    if loads_imag:
        report["loads_imag_N"] = force.imag.tolist()
    return report


def recover(structure, materials, initial, samples):
    """Add incremental strain stresses to the frozen thermoelastic field."""
    from ._base_stress import CellStress
    cells = list(range(len(structure["tetrahedra"])))
    stress = CellStress(dict(structure, materials=materials), cells)
    preload = np.asarray(initial["stress_Pa"])
    for sample in samples:
        incremental, _ = stress._fields(np.asarray(sample["relative_m"]).ravel())
        total = preload + incremental - sample.pop("_thermal_correction", 0.)
        normal = total[:, :3]
        differences = normal-np.roll(normal, 1, axis=1)
        vm = np.hypot.reduce(np.column_stack((differences/np.sqrt(2), total[:, 3:]*np.sqrt(3))), axis=1)
        sample.update(stress_Pa=total.tolist(), von_mises_Pa=vm.tolist())


def _summary(samples):
    stress = np.asarray([s["von_mises_Pa"] for s in samples])
    i, cell = np.unravel_index(np.argmax(stress), stress.shape)
    tension = np.asarray([s["tie_tension_N"] for s in samples])
    events = [i for i,s in enumerate(samples) if s["changed_samples"] or s["changed_ties"]]
    return dict(peak_von_mises_Pa=float(stress[i, cell]), peak_cell=int(cell),
                peak_time_s=samples[i]["time_s"], changed_indices=events,
                first_change_s=samples[events[0]]["time_s"] if events else None,
                min_tension_N=tension.min(axis=0).tolist(),
                max_tension_N=tension.max(axis=0).tolist())


def _feedback(coupling, rows):
    """Summarize accepted heat increments and node extrema on the drive clock."""
    from math import fsum

    intervals = []
    first = 0
    drive = set(coupling.clock)
    for i, row in enumerate(rows[1:], 1):
        if i != len(rows)-1 and row["time_s"] not in drive:
            continue
        segment = rows[first:i+1]
        temperatures = np.array([r["temperature_K"] for r in segment])
        k, node = np.unravel_index(temperatures.argmax(), temperatures.shape)
        ledger = [r["heat"] for r in segment[1:]]
        intervals.append(dict(
            times_s=[segment[0]["time_s"], row["time_s"]], accepted_steps=i-first,
            absorbed_J={name: fsum(h["projections"][name]["absorbed_J"] for h in ledger)
                        for name in coupling.beams},
            input_J=fsum(h["input_J"] for h in ledger),
            stored_J=fsum(h["stored_J"] for h in ledger),
            rejected_J=fsum(h["rejected_J"] for h in ledger),
            substep_peak_K=float(temperatures[k,node]), continuous_peak_K=None,
            peak_K=float(temperatures[k, node]), peak_time_s=segment[k]["time_s"],
            peak_node_index=int(node), end_max_K=float(temperatures[-1].max())))
        if coupling.feedback_change is not None:
            changes = np.max(np.abs(np.diff(temperatures, axis=0)), axis=1)
            intervals[-1].update(max_node_change_K=float(changes.max()),
                                 over_limit_steps=np.flatnonzero(changes > coupling.feedback_change).tolist())
        first = i
    result = dict(feedback_step_s=coupling.feedback_step, intervals=intervals)
    if coupling.feedback_change is not None:
        result["feedback_change_K"] = coupling.feedback_change
    return result
