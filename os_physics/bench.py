"""Compare sampled bench readings with independently loaded thermal equilibria."""
from copy import deepcopy

import numpy as np

from . import examples, import_contact, ray_monitor, solve as model, surface_contact
from ._tag_pose import observe


def example(post=True, conductance_W_m2K=250):
    job = examples.load("workflow/bench_cycle")
    design = job["inputs"]["design"]
    assembly = design["inputs"]["assembly"]
    if post:
        edits = job["steps"][0]["case"]["variants"]["post"]
        for name, body in assembly["bodies"].items():
            body["mesh"]["text"] = edits[f"inputs/assembly/bodies/{name}/mesh/text"]
    for bath in assembly["baths"]:
        bath["conductance_W_m2K"] = conductance_W_m2K
    sensor = design["steps"][1]["case"]
    for key in ("kind", "near", "far", "criteria"):
        del sensor[key]
    return dict(assembly=assembly, detector=sensor, near="optic", far="reference",
                switch_s=301, limit_rad=1e-6, limit_K=.05, dwell_s=40,
                extension_s=60, max_extensions=12)


def _phase(samples, history, target, limit_rad, limit_K, dwell_s, missing):
    rows = []
    start = None
    for sample, step in zip(samples, history):
        t = step["time_s"]
        error = float(np.max(abs(np.subtract(step["temperature_K"], target["temperature_K"]))))
        for core, steady in zip(step.get("tie_cores", []), target.get("tie_cores", []), strict=True):
            error = max(error, abs(core["core_K"]-steady["core_K"]))
        reading = sample["reading_rad"] if t not in missing else None
        delta = None
        if reading is not None and target["reading_rad"] is not None:
            delta = float(np.linalg.norm(np.subtract(reading, target["reading_rad"])))
        if delta is None or delta > limit_rad or error > limit_K:
            start = None
        elif start is None:
            start = t
        rows.append(dict(time_s=t, max_error_K=error, reading_rad=reading,
                         error_rad=delta, unavailable=t in missing, detected=sample["detected"]))
    settled = start is not None and t-start >= dwell_s
    status = "settled" if settled else "unresolved"
    if target["reading_rad"] is None:
        status = "missing_reference"
    return dict(status=status, samples=rows, elapsed_s=start-rows[0]["time_s"] if settled else None,
                missed_s=[r["time_s"] for r in rows if r["reading_rad"] is None])


def _adjacent(history, samples, width, missing):
    angles = []
    temperatures = []
    motion = []
    for j in range(width, 2*width+1):
        a, b = history[j], history[j-width]
        du = np.subtract(a["structure"]["displacement_m"], b["structure"]["displacement_m"])
        motion.append(float(np.max(np.linalg.norm(du, axis=1))))
        temperatures.append(float(np.max(abs(np.subtract(a["temperature_K"], b["temperature_K"])))))
        for x, y in zip(a.get("tie_cores", []), b.get("tie_cores", []), strict=True):
            temperatures.append(abs(x["core_K"]-y["core_K"]))
        x, y = samples[j]["reading_rad"], samples[j-width]["reading_rad"]
        if (x is not None and y is not None and a["time_s"] not in missing
                and b["time_s"] not in missing):
            angles.append(float(np.linalg.norm(np.subtract(x, y))))
    return dict(max_delta_m=max(motion), max_delta_K=max(temperatures), paired=len(angles),
                           total=width+1, max_observed_delta_rad=max(angles, default=None))


def _cycles(samples, history, targets, width, switch, cycles,
            limit_rad, limit_K, dwell_s, missing):
    """Nominal deadlines exclude any extra recovery steps after the last cycle."""
    rows = []
    for n in range(cycles):
        first = n*width
        last = first+width
        window = slice(first+switch, last+1)
        cool = _phase(samples[window], history[window], targets["cool"],
                      limit_rad, limit_K, dwell_s, missing)
        # Optimistic tail admits unobserved angles, but retains every
        # measured violation and all computed temperatures.
        earliest = history[last]["time_s"]-dwell_s
        possible = False
        for sample in reversed(cool["samples"]):
            angle = sample["error_rad"]
            if sample["max_error_K"] > limit_K or (angle is not None and angle > limit_rad):
                break
            if sample["time_s"] <= earliest:
                possible = True
                break
        end = history[last]
        path = history[first+1:last+1]
        row = dict(cycle=n+1, deadline_failed=int(not possible), end_s=end["time_s"], recovery=cool["status"],
                   elapsed_s=cool["elapsed_s"], missed_s=cool["missed_s"],
                   slip_work_J=sum(sum(h["slip_work_J"]) for h in path),
                   input_J=sum(h["input_J"] for h in path),
                   anchor_change_m=np.subtract(end["anchor_m"], history[first]["anchor_m"]).tolist(),
                   anchor_from_seating_m=np.subtract(end["anchor_m"], history[0]["anchor_m"]).tolist())
        if n:
            row["previous"] = _adjacent(history[first-width:last+1], samples[first-width:last+1],
                                        width, missing)
        rows.append(row)
    missed = [r["cycle"] for r in rows if r["recovery"] != "settled"]
    failed = [r["cycle"] for r in rows if r["deadline_failed"]]
    return dict(rows=rows, unconfirmed_cycles=missed, unconfirmed_fraction=len(missed)/cycles,
                failed_cycles=failed, failed_fraction=len(failed)/cycles)


def _extend(case, result, extension_s, log=None):
    """Continue a compiled fixed-pair bench at constant last-stage loading."""
    return _append(case, result, [extension_s], log)


def _append(case, result, offsets, log=None):
    """Repeat the last block at new absolute times from its accepted end state."""
    steps = case["steps"]
    times = case["thermal"]["times_s"]
    ledger = case["metadata"].get("volume_loads", {})
    start = len(steps)
    width = len(offsets)
    for index in range(start-width, start):
        if str(index) in ledger:
            ledger[str(index+width)] = deepcopy(ledger[str(index)])
    steps.extend(deepcopy(steps[-width:]))
    base = times[-1]
    times.extend(base+dt for dt in offsets)
    args = {k: v for k, v in case.items() if k not in ("kind", "metadata")}
    if log is None:
        increment = surface_contact._advance(**args, start=start, restart=result["history"][-1])
    else:
        increment = _record(case, log, result["history"])
    result["times_s"] = increment["times_s"]
    result["history"].extend(increment["history"])
    return increment


def solve(assembly, detector, near, far, switch_s, limit_rad, limit_K, dwell_s,
          extension_s, max_extensions, missing_s=(), trigger=None, cycles=1, phase_check=None, seating_steps=1,
          max_extra_cycles=0):
    """Hold the final stage through bounded cooling extensions. Retain accepted friction states."""
    return _run(**locals())


def journal(directory, *, revision, source, resume=False, **job):
    """Persist the nominal transient and any added cycles or cooling steps."""
    log = _open_series(directory, "bench", job, source, revision, resume)
    result = _run(**job, log=log)
    if len(result["mount"]["result"]["history"]) != log.count:
        raise ValueError("saved history extends past the current bench decision")
    return result


def _open_series(directory, analysis, job, source, revision, resume, trusted_steps=0):
    from .field_store import Journal

    fields = dict(temperature=dict(path="temperature_K", unit="K", dtype="float64"),
                  displacement=dict(path="structure/displacement_m", unit="m", dtype="float64"))
    return Journal(directory, fields, frame=job["assembly"]["frame"], revision=revision,
                   source=source, case=dict(analysis=analysis, job=job), resume=resume, _trusted_steps=trusted_steps)


def _save_cycle(log,row,first,steps):
    import hashlib
    import json
    from tempfile import TemporaryDirectory
    from pathlib import Path
    from .field_store import _digest, _json

    state = dict(case=log.key, latest=row, first_confirmed_cycle=first, steps=steps,
                 anchor=_digest(log._path(steps-1)/"checks.json"))
    raw = json.dumps(state,allow_nan=False)
    with TemporaryDirectory(dir=log.root) as temp:
        path = Path(temp)/"checkpoint"
        _json(path,dict(state=raw,digest=hashlib.sha256(raw.encode()).hexdigest()))
        path.replace(log.root/"cycle-1.json")


def _load_cycle(directory):
    import hashlib
    from pathlib import Path
    from . import project
    from .field_store import _digest

    path = Path(directory)/"cycle-1.json"
    if not path.exists():
        return None
    record = project.loads(path.read_text(encoding="utf8"))
    raw = record["state"]
    if hashlib.sha256(raw.encode()).hexdigest() != record["digest"]:
        raise ValueError("cycle checkpoint checksum mismatch")
    state = project.loads(raw)
    if _digest(path.parent/"case.json") != state["case"]:
        raise ValueError("cycle checkpoint case mismatch")
    return state


def stream_cycles(directory, assembly, cycles, *, revision, source, seating_steps=1,
                  resume=False, through=None, monitor=None, stop_on_confirmation=False, checkpoint=False):
    """Solve a fixed number of periods without retaining prior fields in memory."""
    through = cycles if through is None else through
    if (type(cycles) is not int or type(through) is not int or not 1 <= through <= cycles
            or type(seating_steps) is not int or not 1 <= seating_steps < len(assembly["stages"])):
        raise ValueError("give a seating prefix and a positive cycle range")
    case = deepcopy(assembly)
    observations = case.pop("observations", None)
    if type(stop_on_confirmation) is not bool or (stop_on_confirmation and monitor is None):
        raise ValueError("stop_on_confirmation requires a monitor")
    if {"beams","retrace","vibration","instrument","contact_state"} & case.keys():
        raise ValueError("use a fixed contact assembly without optical feedback or pulse")
    compiled, surfaces, *_ = import_contact._assemble(**case)
    args = {k:v for k,v in compiled.items() if k not in ("kind","metadata")}
    clock = args["thermal"]["times_s"]
    end = len(args["steps"])
    if len(clock) != end+1:
        raise ValueError("give one time interval per stage")
    offsets = [t-clock[seating_steps] for t in clock[seating_steps+1:]]
    width = len(offsets)
    job = dict(assembly=assembly, cycles=cycles, seating_steps=seating_steps)
    if monitor is not None:
        job["monitor"] = monitor
    if type(checkpoint) is not bool or (checkpoint and monitor is None):
        raise ValueError("checkpoint requires a monitor")
    state = _load_cycle(directory) if resume and checkpoint else None
    completed = state["latest"]["cycle"] if state else 0
    trusted = state["steps"] if state else 0
    if state and (not 1 <= completed <= through or trusted != seating_steps+completed*width):
        raise ValueError("cycle checkpoint outside requested range")
    log = _open_series(directory,"bench_stream",job,source,revision,resume,trusted)
    if state:
        from .field_store import _digest
        if _digest(log._path(trusted-1)/"checks.json") != state["anchor"]:
            raise ValueError("cycle checkpoint anchor changed")
    if log.count > seating_steps+through*width:
        raise ValueError("through precedes committed steps")

    def accept(index,row):
        if index+shift != log.count:
            raise ValueError("bench step out of sequence")
        log.append(row)

    def periods():
        nonlocal shift
        if state:
            # Continue the exact sequence of additions from the accepted
            # end time, even if later steps outlived a checkpoint write.
            clock[-1] = log.read(trusted-1)["time_s"]
        for period in range(completed,through):
            shift = period*width
            if period:
                base = clock[-1]
                clock[seating_steps:] = [base]+[base+t for t in offsets]
            start = log.count-shift
            if start < end:
                prior = log.read(log.count-1) if log.count else None
                if prior and prior["time_s"] != clock[start]:
                    raise ValueError("bench clock changed")
                surface_contact._advance(**args,start=start,restart=prior,accept=accept)
            yield shift+seating_steps-1

    shift = 0
    if monitor is not None:
        return _online(periods(), log, compiled, surfaces, observations, cycles, width,
                       offsets[-1], stop_on_confirmation, checkpoint, state, **monitor)
    for _ in periods():
        pass
    return dict(completed=through,steps=log.count,end_s=log.time_s)


def _online(periods, log, compiled, surfaces, observations, cycles, width, period,
            stop, checkpoint, state, *, detector, near, far, phase_check, missing_s=()):
    from ._cycle_gates import stream
    if (not detector.get("spot") or not observations or
            any(detector.get(k) is not None for k in ("opaque", "criteria", "exposures"))):
        raise ValueError("use a passive spot on named observations and phase_check windows")
    xyz = np.asarray(compiled["structure"]["nodes_m"])

    def measure(first):
        history = [log.read(i) for i in range(first, first+width+1)]
        fields = dict(history=history, frame=compiled["structure"]["frame"])
        faces = observe(xyz, surfaces, fields, observations)
        sensor = ray_monitor.solve(near=faces[near], far=faces[far], **detector)
        return history,sensor["samples"],sensor["reference"]

    row = state["latest"] if state else None
    first_confirmed = state["first_confirmed_cycle"] if state else None

    def paths():
        previous = None
        if state:
            if stop and row["repeatable"] and state["steps"] == log.count:
                return
            previous,last_samples,_ = measure(state["steps"]-width-1)
        for first in periods:
            history,samples,reference = measure(first)
            comparison = None
            if previous is not None:
                comparison = _adjacent(previous[:-1]+history, last_samples[:-1]+samples,
                                       width, missing_s)
            previous, last_samples = history, samples
            yield samples, reference, dict(previous=comparison)

    for row in stream(paths(), detector["baseline_m"], period, cycles, missing_s,
                      _prior=row, **phase_check):
        if row["repeatable"] and first_confirmed is None:
            first_confirmed = row["cycle"]
        if checkpoint:
            _save_cycle(log,row,first_confirmed,len(compiled["steps"])+(row["cycle"]-1)*width)
        # Never truncate a committed prefix when resuming with early stopping.
        if stop and row["repeatable"] and log.count == len(compiled["steps"])+(row["cycle"]-1)*width:
            break
    return dict(completed=row["cycle"], steps=log.count, end_s=log.time_s,
                first_confirmed_cycle=first_confirmed, latest=row)


def rolling(directory, window, *, through=None):
    """Read a moving window of complete nominal and additional cycles from a bench journal."""
    from pathlib import Path
    from . import field_store as store, project

    root = Path(directory)
    record = root/"case.json"
    spec = project.loads(record.read_text(encoding="utf8"))
    if spec["format"] != "os-physics/journal-1" or spec["case"].get("analysis") not in ("bench","bench_stream"):
        raise ValueError("give a bench journal")
    key = store._digest(record)
    job = spec["case"]["job"]
    seat = job.get("seating_steps",1)
    clock = job["assembly"]["thermal"]["times_s"]
    offsets = [t-clock[seat] for t in clock[seat+1:]]
    width = len(offsets)
    nominal = job.get("cycles",1)
    def path(index):
        return root/f"step-{index:09d}"

    # A run can end with arbitrarily many cooling extensions. Step counts
    # alone cannot distinguish those from additional complete periods.
    maximum = nominal
    marker = root/"periods.json"
    if marker.exists():
        saved = project.loads(marker.read_text(encoding="utf8"))
        maximum = saved["completed"]
        if (saved["case"] != key or type(maximum) is not int or
                not nominal < maximum <= nominal+job.get("max_extra_cycles",0)):
            raise ValueError("invalid bench period marker")
    if through is None:
        # Committed steps form a prefix under the single writer.
        lo, hi = 0, maximum
        while lo<hi:
            mid = (lo+hi+1)//2
            if path(seat+width*mid-1).is_dir():
                lo = mid
            else:
                hi = mid-1
        through = lo
    if (type(window) is not int or type(through) is not int or
            not 1 <= window <= through <= maximum):
        raise ValueError("select a complete window within committed cycles")
    rows = []
    first = through-window+1
    base = clock[seat]
    for cycle in range(1,through+1):
        if cycle >= first:
            work = energy = peak = 0.
            core = None
            for j,offset in enumerate(offsets):
                step = path(seat+(cycle-1)*width+j)
                if not step.is_dir():
                    raise ValueError("missing step in selected cycles")
                row = store._read_step(step,key)
                expected = clock[seat+1+j] if cycle==1 else base+offset
                if row["time_s"] != expected:
                    raise ValueError("bench clock changed")
                work += sum(row["slip_work_J"])
                energy += row["input_J"]
                peak = max(peak,max(row["temperature_K"]))
                for tie in row.get("tie_cores",[]):
                    core = max(core or 0.,tie["core_K"])
            rows.append(dict(cycle=cycle,end_s=row["time_s"],input_J=energy,slip_work_J=work,
                             sampled_peak_K=peak,sampled_core_peak_K=core))
        base = clock[-1] if cycle==1 else base+offsets[-1]
    stats = {}
    for name in ("input_J","slip_work_J","sampled_peak_K","sampled_core_peak_K"):
        values = [r[name] for r in rows if r[name] is not None]
        if values:
            stats[name] = dict(mean=float(np.mean(values)), maximum=max(values),
                               population_std=float(np.std(values)))
    return dict(rows=rows, statistics=stats, source=spec["source"], revision=spec["revision"],
                frame=spec["frame"], nominal_cycles=nominal)


def _commit_period(log, completed):
    from .field_store import _json
    from .project import loads

    marker = log.root/"periods.json"
    if marker.exists():
        prior = loads(marker.read_text(encoding="utf8"))
        if prior["case"] != log.key:
            raise ValueError("bench period marker belongs to another case")
        if prior["completed"] >= completed:
            return
    from tempfile import TemporaryDirectory
    from pathlib import Path
    with TemporaryDirectory(dir=log.root) as temp:
        pending = Path(temp)/"periods.json"
        _json(pending, dict(case=log.key, completed=completed))
        pending.replace(marker)


def _record(case, log, history):
    """Recover the requested range and advance only its unfinished suffix."""
    args = {k:v for k,v in case.items() if k not in ("kind","metadata")}
    start = len(history)
    stop = len(case["steps"])
    rows = []
    for i in range(start, min(stop, log.count)):
        row = log.read(i)
        if row["time_s"] != case["thermal"]["times_s"][i+1]:
            raise ValueError("bench clock changed")
        rows.append(row)

    def accept(index, row):
        if log.count != index:
            raise ValueError("bench step out of sequence")
        log.append(row)
        rows.append(row)

    restart = rows[-1] if rows else history[-1] if history else None
    result = surface_contact._advance(**args, start=start+len(rows), restart=restart, accept=accept)
    result.update(history=rows, kind=case["kind"], metadata=case["metadata"])
    return result


def _run(assembly, detector, near, far, switch_s, limit_rad, limit_K, dwell_s,
          extension_s, max_extensions, missing_s=(), trigger=None, cycles=1, phase_check=None, seating_steps=1,
          max_extra_cycles=0, *, log=None):
    """Hold the final stage through bounded cooling extensions. Retain accepted friction states."""
    if (any(type(x) not in (int, float) or not 0 <= x < np.inf
            for x in [switch_s, limit_K, limit_rad, dwell_s, extension_s, *missing_s])
            or not extension_s or type(max_extensions) is not int or max_extensions < 0):
        raise ValueError("use nonnegative limits and count, positive extension_s")
    if type(cycles) is not int or cycles < 1:
        raise ValueError("cycles must be a positive integer")
    if phase_check is not None and (cycles < 2 or not detector.get("spot")):
        raise ValueError("phase_check requires multiple cycles and a spot")
    if (type(max_extra_cycles) is not int or max_extra_cycles < 0
            or (max_extra_cycles and phase_check is None)):
        raise ValueError("max_extra_cycles requires a nonnegative integer and a phase_check")
    case = deepcopy(assembly)
    clock = case["thermal"]["times_s"]
    stages = case["stages"]
    if type(seating_steps) is not int or not 1 <= seating_steps < len(stages)-1:
        raise ValueError("provide seating_steps before heating and cooling")
    if (switch_s not in clock[seating_steps+1:-1] or len(stages) != len(clock)-1
            or {"beams", "retrace", "vibration", "instrument", "contact_state"} & case.keys()):
        raise ValueError("use staged heating and cooling separated by a sampled switch_s")
    i = clock.index(switch_s)-1

    def measure(faces, static=False):
        a, b = [deepcopy(faces[name]) for name in (near, far)]
        if static:
            for face in (a, b):
                face["history"][0]["time_s"] = 0.
        return ray_monitor.solve(near=a, far=b, **detector)

    steady = {k: case["thermal"][k] for k in ("conductivity_W_mK", "reference_K", "conductivity_law") if k in case["thermal"]}
    targets = {}
    for name, stage in (("warm", stages[i]), ("cool", stages[-1])):
        field = import_contact.solve(**dict(case, thermal=steady, stages=[stage]))
        step = field["result"]["history"][0]
        targets[name] = dict(reading_rad=measure(field["observations"], True)["samples"][0]["reading_rad"],
                             **{k: step[k] for k in ("input_W", "balance_W", "residual_W",
                                                     "temperature_K", "mismatch_K")})
        if "tie_cores" in step:
            targets[name]["tie_cores"] = step["tie_cores"]
    # Seat once. Repeat every subsequent interval, including changes in preload.
    seat = seating_steps-1
    width = len(stages)-seating_steps
    offsets = [t-clock[seating_steps] for t in clock[seating_steps+1:]]
    template = stages[seating_steps:]
    for _ in range(cycles-1):
        base = clock[-1]
        clock.extend(base+dt for dt in offsets)
        stages.extend(deepcopy(template))
    i -= seat
    observations = case.pop("observations")
    compiled, surfaces, restraints, _ = import_contact._assemble(**case)
    clock = compiled["thermal"]["times_s"]
    xyz = np.asarray(compiled["structure"]["nodes_m"])
    result = model(compiled) if log is None else _record(compiled, log, [])
    history = result["history"]
    fitted = observe(xyz, surfaces, result, observations)
    monitor = measure(fitted)
    samples = monitor["samples"]
    extra = {}
    nominal = cycles
    for added in range(max_extra_cycles+1):
        if cycles > 1:
            extra["repetition"] = _cycles(samples[seat:], history[seat:], targets, width, i, cycles,
                                          limit_rad, limit_K, dwell_s, missing_s)
        if phase_check is None:
            break
        from ._cycle_gates import evaluate
        periodic = evaluate(samples[seat:], monitor["reference"], detector["baseline_m"],
                            width, extra["repetition"], missing_s, **phase_check)
        extra["periodic"] = periodic
        if not max_extra_cycles:
            break
        if not added:
            deadline = {k: periodic[k] for k in ("deadline_failed","deadline_unconfirmed")}
        confirmed = not periodic["deadline_unconfirmed"]
        if confirmed or added == max_extra_cycles:
            extra["continuation"] = dict(nominal_cycles=nominal, completed_cycles=cycles,
                added_cycles=added, end_s=clock[-1], status="confirmed" if confirmed else "unresolved",
                nominal_deadline=deadline)
            break
        increment = _append(compiled, result, offsets, log)
        if log is not None:
            _commit_period(log, cycles+1)
        current = observe(xyz, surfaces, increment, observations)
        for name, face in current.items():
            for row in face["history"]:
                row["index"] += len(history)-width
                fitted[name]["history"].append(row)
        monitor = measure(fitted)
        samples = monitor["samples"]
        cycles += 1
    start = seat+(cycles-1)*width
    attempts = []
    for count in range(max_extensions+1):
        phases = {name: _phase(samples[s], history[s], targets[name], limit_rad,
                               limit_K, dwell_s, missing_s)
                  for name, s in (("warm", slice(start, start+i+1)), ("cool", slice(start+i, None)))}
        cool = phases["cool"]
        attempts.append(dict(end_s=clock[-1], status=cool["status"],
                             last=cool["samples"][-1]))
        if cool["status"] != "unresolved" or count == max_extensions:
            break
        increment = _extend(compiled, result, extension_s, log)
        current = observe(xyz, surfaces, increment, observations)
        for name, face in current.items():
            row = face["history"][0]
            row["index"] = len(history)-1
            fitted[name]["history"].append(row)
        if any(detector.get(k) is not None for k in ("criteria", "exposures", "opaque")):
            samples = measure(fitted)["samples"]
        else:
            samples.extend(measure(current)["samples"])
    vibration = None
    if trigger is not None:
        if "stage" in trigger or "transient" not in trigger:
            raise ValueError("provide a transient trigger without stage")
        extra["trigger"] = dict(status="withheld")
        if cool["status"] == "settled":
            vibration = dict(trigger, stage=len(history)-1)
    field = import_contact._report(compiled, result, surfaces, restraints,
                                   observations, vibration, fitted=fitted)
    if vibration is not None:
        pulse = field["vibration"]
        extra["trigger"] = dict(status="fired", time_s=clock[-1],
                                detector=ray_monitor.solve(
                                    near=pulse["observations"][near],
                                    far=pulse["observations"][far], **detector))
    return dict(**extra, targets=targets, phases=phases, attempts=attempts, extensions=count,
                end_s=clock[-1], mount=field, samples=samples)


def risk_example():
    """Pair post and direct designs under the same correlated thermal contacts."""
    def design(post):
        case = example(post)
        case.update(cycles=2, max_extensions=0)
        return case

    paths = [f"assembly/baths/{i}/conductance_W_m2K" for i in (0, 1)]
    readings = {f"repetition/{name}_fraction": "1" for name in ("failed", "unconfirmed")}
    criteria = {path: dict(target=0, limit=0, tie=0) for path in readings}
    return dict(source="Synthetic common foot finish. Require every sampled cooling deadline.",
                analysis="bench", model=design(True), parameters=dict.fromkeys(paths, "W/(m² K)"),
                readings=readings, samples=[
                    dict(probability=p, values=dict.fromkeys(paths, h))
                    for p, h in ((.25, 250), (.75, 2000))],
                comparison=dict(model=design(False), criteria=criteria))


if __name__ == "__main__":
    import json
    import sys
    case = json.load(sys.stdin) if "-" in sys.argv else example()
    print(json.dumps(case if "--emit" in sys.argv else solve(**case), allow_nan=False))
