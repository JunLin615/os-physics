"""Nonlinear average acceleration increments from a tagged equilibrium."""
from copy import deepcopy
from hashlib import sha256
import json

import numpy as np
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import spsolve

from . import _sparse
from .import_contact import _step, _weights
from ._mount_events import locate
from ._mount_drive import BaseDrive, BasePath
from .surface_contact import _array, _law


def coefficient(value, temperature):
    if isinstance(value, dict):
        if set(value) != {"K", "values"} or temperature is None:
            raise ValueError("damping tables need K, values and a thermal preload")
        n = len(value["K"])
        t = _array(value["K"], (n,), "K")
        y = _array(value["values"], (n,), "values")
        if (n < 2 or np.any(np.diff(t) <= 0) or t[0] <= 0 or np.any(y <= 0)
                or np.any(temperature < t[0]) or np.any(temperature > t[-1])):
            raise ValueError("positive damping table must span temperature without extrapolation")
        return np.interp(temperature, t, y)
    if type(value) not in (int, float) or not 0 <= value < np.inf:
        raise ValueError("use finite nonnegative damping or mass_per_s")
    return value


class _Dashpots:
    """Directional viscous elements between two mean face velocities."""
    def __init__(self, specs, x, surfaces, thermal, temperature, *, transient=False):
        self.tables = []
        coefficients, traces, deposits = [], [], []
        optional = {"heat_fractions"}
        if transient:
            optional.add("quadratic_N_s2_m2")
        quadratic = []
        for spec in specs:
            required = {"a", "b", "axis", "damping_N_s_m"}
            if not isinstance(spec, dict) or set(spec)-optional != required:
                raise ValueError("give dashpot a, b, axis, damping_N_s_m and optional heat_fractions")
            q = spec.get("quadratic_N_s2_m2", 0.)
            if type(q) not in (int, float) or not 0 <= q < np.inf:
                raise ValueError("use finite nonnegative dashpot quadratic_N_s2_m2")
            quadratic.append(q)
            c = spec["damping_N_s_m"]
            table = c if isinstance(c, dict) else None
            axis = _array(spec["axis"], (3,), "dashpot axis")
            if ((table is None and (type(c) not in (float, int) or not 0 <= c < np.inf or (not c and not q)))
                    or abs(np.linalg.norm(axis)-1) > 1e-10):
                raise ValueError("use nonnegative damping with at least one positive term and a unit dashpot axis")
            split = _array(spec.get("heat_fractions", [0, 0]), (2,), "dashpot heat_fractions")
            if np.any(split < 0) or split.sum() > 1 or (np.any(split) and not thermal):
                raise ValueError("dashpot heat_fractions need pulse heat and shares summing to at most one")
            weights = np.zeros((2, len(x)))
            for w, key in zip(weights, ("a", "b")):
                face = tuple(spec[key])
                if face not in surfaces:
                    raise ValueError("select named dashpot faces")
                ids, values = _weights(x, surfaces[face])
                np.add.at(w, ids, values)
            difference = weights[0]-weights[1]
            if not np.any(difference):
                raise ValueError("use distinct dashpot faces")
            if table is not None:
                self.tables.append((len(coefficients), table, weights.mean(axis=0)))
            coefficients.append(0. if table is not None else c)
            traces.append(np.outer(difference, axis).ravel())
            deposits.append(split @ weights)
        self.q = np.asarray(quadratic, float)
        self.nonlinear = bool(self.q.any())
        self.c = np.asarray(coefficients, float)
        self.trace = csr_matrix(traces)
        self.deposit = csr_matrix(deposits).T
        self.refresh(temperature)

    def refresh(self, temperature):
        for i, law, weights in self.tables:
            self.c[i] = coefficient(law, None if temperature is None else weights @ temperature)
        self.matrix = (self.trace.T @ diags(self.c) @ self.trace).tocsr()

    def resistance(self, velocity):
        if not self.nonlinear:
            return self.matrix @ velocity
        speeds = self.trace @ velocity
        return self.trace.T @ ((self.c+self.q*abs(speeds))*speeds)

    def tangent(self, velocity):
        if not self.nonlinear:
            return self.matrix
        derivative = self.c+2*self.q*abs(self.trace @ velocity)
        return self.trace.T @ diags(derivative) @ self.trace

    def loss(self, mean_velocity, dt):
        speeds = self.trace @ mean_velocity
        return dt*(self.c+self.q*abs(speeds))*speeds**2

    def fields(self, velocity, loss):
        speeds = self.trace @ velocity
        return dict(dashpot_speed_m_s=speeds.tolist(), dashpot_force_on_a_N=(-(self.c+self.q*abs(speeds))*speeds).tolist(),
                    dashpot_loss_J=loss.tolist())


def _drives(times, restraints, supports):
    records = []
    occupied = set()
    for support in supports:
        if set(support) != {"face", "times_s", "accel_m_s2"}:
            raise ValueError("give face, times_s and accel_m_s2 per support")
        ids = sorted(set(restraints.get(tuple(support["face"]), [])))
        if not ids or occupied.intersection(ids):
            raise ValueError("supports require disjoint fixed axes on named faces")
        occupied.update(ids)
        count = len(support["times_s"])
        clock = _array(support["times_s"], (count,), "support times_s")
        values = _array(support["accel_m_s2"], (count, 3), "accel_m_s2")
        if count < 2 or clock[0] != 0 or clock[-1] != times[-1] or np.any(np.diff(clock) <= 0):
            raise ValueError("increase support times_s from zero to the final transient time")
        if any(np.any(values[:, j]) for j in set(range(3))-{d % 3 for d in ids}):
            raise ValueError("drive only fixed axes on a support")
        records.append((ids, clock, values))
    union = np.unique(np.concatenate([times]+[r[1] for r in records]))
    return union, records


def _digest(data):
    return sha256(json.dumps(data, sort_keys=True, allow_nan=False,
                             separators=(",", ":")).encode()).hexdigest()


class PulseCheckpoint:
    """Restart only on the original grid, between completed adaptive intervals."""
    def __init__(self, case, stage, pulse, geometric, stop, resume):
        self.job = _digest([case, stage, pulse, geometric])
        self.stop = stop
        self.saved = None
        self.state = None
        if resume is not None:
            if (not isinstance(resume, dict) or resume.get("job") != self.job
                    or resume.get("digest") != _digest([self.job, resume.get("state")])):
                raise ValueError("pulse checkpoint or source changed")
            self.state = deepcopy(resume["state"])

    def grid(self, union):
        start = self.state["sample"]["time_s"] if self.state else 0.
        if self.stop is not None:
            if (type(self.stop) not in (float, int) or self.stop not in union
                    or not start < self.stop < union[-1]):
                raise ValueError("stop_s must be a later interior pulse grid time")
            union = union[union <= self.stop]
        return union[union > start] if self.state else union

    def save(self, sample, acceleration, anchors, offset):
        record = deepcopy(sample)
        if "_thermal_correction" in record:
            record["_thermal_correction"] = record["_thermal_correction"].tolist()
        state = dict(sample=record, acceleration=acceleration.tolist(),
                     anchors=anchors.tolist(), offset=np.asarray(offset).tolist())
        self.saved = dict(job=self.job, state=state, digest=_digest([self.job, state]))


def integrate(x, surfaces, restraints, K, M, free, springs, B, area, normal, params, links, extension,
              row, coupling, update, *, times_s, mass_per_s, loads=None, base_m_s2=None, tolerance_N=1e-8,
              max_iterations=30, supports=(), event_step_s=None, dashpots=(), checkpoint=None,
              base_rotation=None, accelerometers=None, inertial_observations=False):
    if event_step_s is not None and (type(event_step_s) not in (int, float)
                                     or not 0 < event_step_s < np.inf):
        raise ValueError("use a finite positive event_step_s")
    if not isinstance(times_s, list) or len(times_s) < 2:
        raise ValueError("use at least two transient times_s")
    n = len(times_s)
    times = _array(times_s, (n,), "times_s")
    mass_law = mass_per_s
    initial_temperature = row.get("temperature_K")
    if isinstance(mass_law, dict):
        mass_per_s = float(coefficient(mass_law, None if initial_temperature is None
                                       else np.mean(initial_temperature)))
    if (times[0] != 0 or np.any(np.diff(times) <= 0) or type(mass_per_s) not in (int, float)
            or not 0 <= mass_per_s < np.inf or type(tolerance_N) not in (int, float)
            or not 0 < tolerance_N < np.inf or type(max_iterations) is not int or max_iterations < 1):
        raise ValueError("check times increasing from zero, damping, tolerance_N and iteration limit")
    if loads is None:
        loads = [[] for _ in times]
    if not isinstance(loads, list) or len(loads) != n or not all(isinstance(v, list) for v in loads):
        raise ValueError("give one list of face loads per transient time")
    base = np.zeros((n, 3)) if base_m_s2 is None else _array(base_m_s2, (n, 3), "base_m_s2")

    motion = BaseDrive(x, surfaces, base_rotation, accelerometers, times=times)
    illumination = coupling is not None and coupling.inertial is not None
    if base_rotation is not None and illumination and coupling.crossings:
        raise ValueError("inertial crossings require pure translation, use substeps for rocking")
    path = None
    if illumination or inertial_observations:
        path = BasePath(motion, base, coupling.inertial if illumination else 0.)

    if not isinstance(dashpots, (list, tuple)):
        raise ValueError("give a list of dashpots")
    devices = (_Dashpots(dashpots, x, surfaces, coupling is not None, initial_temperature, transient=True)
               if dashpots else None)
    reference = np.asarray(row["structure"]["displacement_m"]).ravel()
    anchors = np.asarray(row["anchor_m"])
    initial = np.asarray(row["force_N"]).ravel()
    ids = np.arange(B.shape[0]).reshape(-1, 3)
    links.set_shortening(extension)
    u = np.zeros(x.size)
    v = np.zeros_like(u)
    radial0 = links.radial(reference)
    tension0 = links.force(u)
    previous = np.asarray(row["state"])
    taut = tension0 > 0
    samples = []
    offset = 0.

    union, records = _drives(times, restraints, supports)
    if coupling is not None:
        union = coupling.grid(union, times, base, path)
    if checkpoint is not None:
        union = checkpoint.grid(union)
        if checkpoint.state:
            saved = checkpoint.state
            sample = saved["sample"]
            sample.update(changed_samples=[], changed_ties=[])
            if devices:
                sample["dashpot_loss_J"] = np.zeros_like(devices.c).tolist()
            if coupling is not None:
                coupling.previous = np.asarray(sample["temperature_K"])
                coupling.fluid = sample["heat"].get("coolant_streams")
                links.commit(sample.pop("heat").get("tie_cores", []))
                sample["_thermal_correction"] = np.asarray(sample["_thermal_correction"])
            samples.append(sample)
            previous = np.asarray(sample["state"])
            taut = np.asarray(sample["tie_tension_N"]) > 0
            anchors = np.asarray(saved["anchors"])
            u = np.ravel(sample["relative_m"])
            v = np.ravel(sample["relative_velocity_m_s"])
            a = np.asarray(saved["acceleration"])
            offset = np.asarray(saved["offset"])
            if update is not None:
                K = update(u, sample)
    short_steps = event_step_s is not None or (
        coupling is not None and coupling.feedback_step is not None)
    pending = union[::-1].tolist()
    while pending:
        i = len(samples)
        t = pending.pop()
        j = times.searchsorted(t)
        applied = np.asarray(_step(x, {}, surfaces, loads=loads[j])["loads_N"])
        common = base[j]
        if times[j] != t:
            weight = (times[j]-t)/(times[j]-times[j-1])
            earlier = np.asarray(_step(x, {}, surfaces, loads=loads[j-1])["loads_N"])
            applied = applied + weight*(earlier-applied)
            common = common + weight*(base[j-1]-common)
        common = motion.field(common, t)
        drive = applied.ravel()-M @ common.ravel()
        prescribed = np.zeros_like(u)
        for dofs, clock, values in records:
            vector = np.array([np.interp(t, clock, axis) for axis in values.T])
            prescribed[dofs] = vector[np.asarray(dofs) % 3]
        heat = dict(thermal_time_s=row.get("time_s"))
        if coupling is not None:
            heat.update(thermal_time_s=float(row["time_s"]+t),
                        temperature_K=coupling.previous.tolist())
        if i == 0:
            a = prescribed.copy()
            a[free] = spsolve(M[free][:, free], (drive-M @ a)[free])
            residual = M @ a-drive
            iteration = 0
            pressure, shear, state, gap = map(np.asarray, (
                row["pressure_Pa"], row["shear_Pa"], row["state"], row["effective_gap_m"]))
            force = initial
        else:
            dt = t-samples[-1]["time_s"]
            start = u, v, a
            predictor = u+dt*v+.25*dt**2*a
            mid = v+.5*dt*a

            # On short event steps solve directly for the Newmark
            # correction to avoid subtracting nearly equal displacements.
            def evaluate(unknown):
                if not short_steps:
                    q, delta = unknown, unknown-predictor
                else:
                    q, delta = predictor+unknown, unknown
                accel = (4/dt**2)*delta
                velocity = mid+.5*dt*accel
                # Keep the old anchor through all Newton iterations. Only
                # the accepted endpoint commits the Coulomb return.
                law = _law((B @ (reference+q)).reshape(-1, 3), anchors, normal, params)
                nodal = (area[:, None]*(law[0][:, None]*normal+law[1])).ravel()
                r = (M @ (accel+mass_per_s*velocity) + K @ q + offset - drive - thermal_force
                     - B.T @ (nodal-initial) + links.B.T @ (links.force(q)-tension0))
                if links.guides:
                    r += links.radial(reference+q)-radial0
                if devices:
                    r += devices.resistance(velocity)
                return np.max(abs(r[free])), r, law, nodal, accel, velocity

            failure = f"transient contact unresolved at index {i}, refine times_s"
            unknown = .25*dt**2*prescribed
            if not short_steps:
                unknown = predictor + unknown
            thermal_force = 0.
            trace = []
            iterations = []
            if coupling is not None:
                temperature = coupling.previous
            optical_cut = False
            for _ in range(1 if coupling is None else coupling.limit):
                if coupling is not None:
                    thermal_force, correction = coupling.mechanics(temperature, links, dt)
                    if isinstance(mass_law, dict):
                        mass_per_s = float(coefficient(mass_law, np.mean(temperature)))
                    if devices and devices.tables:
                        devices.refresh(temperature)
                for iteration in range(max_iterations+1):
                    error, residual, law, force, a, v = evaluate(unknown)
                    u = unknown if not short_steps else predictor+unknown
                    if error <= tolerance_N:
                        break
                    if iteration == max_iterations:
                        raise RuntimeError(failure)
                    D = _sparse.matrix(ids, area[:, None, None]*law[2], B.shape[0])
                    J = K + (4/dt**2+2*mass_per_s/dt)*M + B.T @ D @ B
                    if devices:
                        J += (2/dt)*devices.tangent(v)
                    if len(extension):
                        J += links.tangent(u)
                        for guide in links.guides.values():
                            J += guide.tangent(reference+u)
                    change = spsolve(J[free][:, free], -residual[free])
                    for cut in range(20):
                        trial = unknown.copy()
                        trial[free] += (0.5**cut)*change
                        if evaluate(trial)[0] < error:
                            unknown = trial
                            break
                    else:
                        raise RuntimeError(failure)
                if coupling is None:
                    break
                iterations.append(iteration)
                target, ledger = coupling.update(
                    t, dt, law, anchors, u, temperature, samples[-1], .5*(start[1]+v), mass_per_s, devices)
                # A long optical step need not converge before we can
                # identify a path switch. Discard the entire trial.
                optical_cut = coupling.feedback_cut(samples[-1]["time_s"], t, ledger)
                if optical_cut:
                    break
                trace.append(float(np.max(abs(target-temperature))))
                if trace[-1] <= coupling.tolerance:
                    heat.update(temperature_K=ledger.pop("temperature_K"),
                                _thermal_correction=correction, heat=ledger,
                                mismatch_K=trace, newton_iterations=iterations)
                    iteration = sum(iterations)
                    break
                temperature = target
            else:
                raise RuntimeError(f"pulse heat unresolved at index {i}, refine times_s")
            if optical_cut:
                middle = samples[-1]["time_s"] + .5*dt
                if not samples[-1]["time_s"] < middle < t:
                    raise RuntimeError("feedback_step_s below time resolution")
                u, v, a = start
                pending.extend((t, middle))
                continue
            pressure, shear, _, state, updated, gap = law

        error = float(np.max(abs(residual[free])))
        residual[free] = 0.
        tension = links.force(u)
        foundation = -(springs @ u) if springs is not None else np.zeros_like(u)
        if isinstance(mass_law, dict):
            heat["mass_per_s"] = mass_per_s
        if devices and devices.tables:
            heat["damping_N_s_m"] = devices.c.tolist()
        drag = -mass_per_s*(M @ v)
        if devices:
            drag -= devices.resistance(v)
            loss = devices.loss(.5*(start[1]+v), dt) if i else np.zeros_like(devices.c)
            heat.update(devices.fields(v, loss))
        absolute = a.reshape(-1, 3)+common
        sample = dict(
            time_s=float(t), **heat, iterations=iteration, max_free_residual_N=error,
            relative_m=u.reshape(-1, 3).tolist(), relative_velocity_m_s=v.reshape(-1, 3).tolist(),
            absolute_accel_m_s2=absolute.tolist(), **motion.readings(common, absolute),
            loads_N=applied.tolist(), reaction_N=residual.reshape(-1, 3).tolist(),
            foundation_N=foundation.reshape(-1, 3).tolist(),
            drag_N=drag.reshape(-1, 3).tolist(),
            pressure_Pa=pressure.tolist(), shear_Pa=shear.tolist(), state=state.tolist(),
            contact_force_N=force.reshape(-1, 3).tolist(), effective_gap_m=gap.tolist(),
            tie_extension_m=(links.B @ u+links.shortening).tolist(),
            tie_tension_N=tension.tolist(), changed_samples=np.flatnonzero(state != previous).tolist(),
            changed_ties=np.flatnonzero((tension > 0) != taut).tolist())
        if inertial_observations:
            sample["base_pose"] = path.pose(t)
        if links.guides:
            sample["radial"] = [dict(tie=k, **g.report(reference+u))
                                for k, g in links.guides.items()]
        if i:
            if (event_step_s is not None and dt > event_step_s
                    and (sample["changed_samples"] or sample["changed_ties"]
                         or locate([samples[-1], sample], B, normal, links))):
                middle = samples[-1]["time_s"] + .5*dt
                if not samples[-1]["time_s"] < middle < t:
                    raise RuntimeError("event_step_s below time resolution")
                # Neither the Coulomb anchor nor the thermal state has
                # been committed. mechanics() resets link expansion.
                u, v, a = start
                pending.extend((t, middle))
                continue
            if update is not None:
                # Change tangent for the next increment without introducing
                # a restoring force jump at the accepted state.
                following = update(u, sample)
                offset = offset + (K-following) @ u
                K = following
            anchors = updated
            if coupling is not None:
                coupling.previous = target
                coupling.fluid = ledger.get("coolant_streams")
                links.commit(ledger.get("tie_cores", []))
        samples.append(sample)
        previous, taut = state, tension > 0
    if checkpoint is not None and checkpoint.stop is not None:
        checkpoint.save(sample, a, anchors, offset)
    return samples
