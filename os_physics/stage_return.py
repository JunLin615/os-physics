"""Projected finite-cycle state transition of a coupled stage and P1 mount."""
import argparse
from copy import deepcopy
import json
from pathlib import Path

import numpy as np

from . import project, _pulse_faces, solid_pulse
from .stage_cycle_response import _trajectory, _case


def _field(path):
    if path == "stage/motion/brake/prior_work_J":
        return "stage/brake/cumulative_work_J"
    parts = path.split("/")
    if parts[:3] == ["stage","motion","brakes"] and len(parts)==5 and parts[4]=="prior_work_J":
        return f"stage/brakes/{parts[3]}/cumulative_work_J"
    if (parts[:3] == ["stage","motion","pad_brakes"] and len(parts)==6
            and parts[4]=="prior_work_J" and parts[5].isdecimal()):
        return f"stage/pad_brakes/{parts[3]}/cumulative_work_J/{parts[5]}"
    prefix = "mount/initial/tie_core_K/"
    if path.startswith(prefix) and path[len(prefix):].isdecimal():
        return f"solid/tie_cores/{path[len(prefix):]}/core_K"
    prefix = "stage/motion/thermal/brake_tracks/"
    if path.startswith(prefix):
        name, key, *indices = path[len(prefix):].split("/")
        if (len(indices) == {"field_K":3, "centre_m":1, "plastic_m":3}.get(key)
                and all(i.isdecimal() for i in indices)):
            output = {"field_K":"temperature_K", "plastic_m":"elastic/plastic_m"}.get(key,key)
            return f"stage/brake_tracks/{name}/{output}/" + "/".join(indices)
    prefix = "mount/initial/source_shear_Pa/"
    if path.startswith(prefix):
        keys = path[len(prefix):].split("/")
        if len(keys)==2 and keys[0].isdecimal() and keys[1] in ("0","1"):
            return "solid/stops/source_shear_Pa/"+"/".join(keys)
    prefix = "mount/initial/shear_tangent_Pa/"
    if path.startswith(prefix):
        keys = path[len(prefix):].split("/")
        if len(keys)==2 and keys[0].isdecimal() and keys[1] in ("0","1"):
            return "solid/stops/shear_tangent_Pa/"+"/".join(keys)
    if path.startswith(("mount/thermal/initial_K/", "mount/initial/temperature_K/")) and path.split("/")[-1].isdecimal():
        return "solid/temperature_K/"+path.split("/")[-1]
    prefix = "stage/motion/initial/"
    if path.startswith(prefix):
        key, *tail = path[len(prefix):].split("/")
        if key == "stored_J" and not tail:
            return "stage/stored_J"
        if key == "zone_J" and len(tail) == 1:
            return f"stage/brake_zones/{tail[0]}/stored_J"
        if key == "winding_J" and len(tail) == 1:
            return f"stage/servos/{tail[0]}/winding_stored_J"
        if (len(tail) == {"commands_N":2, "held_N":1}.get(key)
                and all(i.isdecimal() for i in tail)):
            return "controller/"+path[len(prefix):]
    for initial, output, variables in [
        ("stage/motion/initial/", "stage/", ("pose_m_rad","velocity_m_rad_s")),
        ("mount/initial/", "solid/", ("relative_m","velocity_m_s"))]:
        if path.startswith(initial):
            suffix = path[len(initial):]
            key, *indices = suffix.split("/")
            if key in variables and len(indices)==2 and all(i.isdecimal() for i in indices):
                return output+suffix
    raise ValueError("select individual mechanical, thermal or controller state coordinates")


def _coordinates(job, units):
    """Enumerate fixed-restraint states with fixed material sample count."""
    stage, mount = job["stage"], job["mount"]
    motion = stage["motion"]
    search = isinstance(mount.get("stops"), dict) and mount["stops"].get("search")
    area = search in ("area", "swept")
    if ((search and search is not True and not area)
            or any("fixed" in load for load in job.get("loads") or ())):
        raise ValueError("full coordinates require fixed restraints and fixed-size face memory")
    initial = motion["initial"]
    structure = mount["structure"]
    n = len(structure["nodes_m"])
    fixed = set(structure.get("fixed", []))
    scales = {}
    groups = set()

    def include(path, group):
        groups.add(group)
        if group not in units:
            raise ValueError(f"missing full scale for {group}")
        scales[path] = units[group]

    # The first axis stores one shared history per paired brake.
    second = {(p["disk"] if isinstance(p, dict) else p)[1]
              for p in motion.get("brake_pairs", [])}
    for name, law in motion.get("brakes", {}).items():
        if "half_capacity_J" in law and name not in second:
            law.setdefault("prior_work_J", 0.)
            include(f"stage/motion/brakes/{name}/prior_work_J", "prior_work_J")
    if "half_capacity_J" in motion.get("brake", {}):
        motion["brake"].setdefault("prior_work_J", 0.)
        include("stage/motion/brake/prior_work_J", "prior_work_J")
    for name, law in motion.get("pad_brakes", {}).items():
        if "half_capacity_J" in law:
            law.setdefault("prior_work_J", [0.]*len(law["pads"]))
            for j in range(len(law["pads"])):
                include(f"stage/motion/pad_brakes/{name}/prior_work_J/{j}", "prior_work_J")
    prefix = "stage/motion/initial/"
    for i in range(len(stage["stages"])):
        for axis in range(6):
            for key in ("pose_m_rad", "velocity_m_rad_s"):
                include(f"{prefix}{key}/{i}/{axis}", key)
    for key in ("relative_m", "velocity_m_s"):
        data = mount.setdefault("initial", {}).setdefault(key, np.zeros((n,3)).tolist())
        if np.any(np.asarray(data).ravel()[list(fixed)]):
            raise ValueError("fixed coordinates must start at zero")
        for i in range(3*n):
            if i not in fixed:
                include(f"mount/initial/{key}/{i//3}/{i%3}",key)
    if isinstance(mount.get("stops"), (dict,str)):
        face = _pulse_faces.Faces(mount["preload"],structure,np.asarray(structure["nodes_m"],float))
        if area:
            index = 0
            for i,patch in enumerate(mount["preload"]["patches"]):
                for _ in patch["faces"]:
                    if np.any(face.params[2,face.index == i] > 0):
                        for j in range(index,index+3):
                            for k in range(2):
                                include(f"mount/initial/source_shear_Pa/{j}/{k}", "source_shear_Pa")
                    index += 3
            if "source_shear_Pa" not in mount["initial"]:
                if np.any(face.q0) or np.any(mount["initial"]["relative_m"]):
                    raise ValueError("specify initial source_shear_Pa for displaced or pre-sheared faces")
                mount["initial"]["source_shear_Pa"] = np.zeros((index,2)).tolist()
        elif search and np.any(face.params[2]>0) and "material_shear_Pa" not in units:
            raise ValueError("use material_shear_Pa for point-search face memory")
        start = mount["initial"]
        if isinstance(mount["stops"],dict) and face.ties.cores:
            start.setdefault("tie_core_K", [v[-1] for v in face.ties.cores.values()])
            for j in range(len(face.ties.cores)):
                include(f"mount/initial/tie_core_K/{j}", "tie_core_K")
        if not area and "shear_tangent_Pa" not in start:
            u = np.ravel(start["relative_m"])
            if search:
                from ._pulse_active import Search
                face.search = Search(face,mount["preload"]["patches"],np.asarray(structure["nodes_m"],float))
                face.search.map(face,u)
            shear = face.trial(u,np.zeros_like(u),face.q0)[1]
            basis = solid_pulse.shear_basis(face.normal)
            start["shear_tangent_Pa"] = np.einsum("ijk,ik->ij",basis,shear).tolist()
        for j,mu in enumerate([] if area else face.params[2]):
            if mu > 0:
                for k in range(2):
                    include(f"mount/initial/shear_tangent_Pa/{j}/{k}",
                            "material_shear_Pa" if search else "shear_tangent_Pa")
    temperature = "mount/thermal/initial_K"
    if mount.get("preload") is not None or "temperature_K" in mount["initial"]:
        mount["initial"].setdefault("temperature_K", list(mount["thermal"]["initial_K"]))
        temperature = "mount/initial/temperature_K"
    for i in range(n):
        include(f"{temperature}/{i}", "temperature_K")
    if "thermal" in motion:
        motion.setdefault("power_W", 0.)
        initial.setdefault("stored_J", 0.)
        include(prefix+"stored_J", "stored_J")
        for key in sorted(motion["thermal"].get("brake_zones", {})):
            initial.setdefault("zone_J", {}).setdefault(key, 0.)
            include(prefix+"zone_J/"+key, "zone_J")
        for name, track in sorted(motion["thermal"].get("brake_tracks", {}).items()):
            base = f"stage/motion/thermal/brake_tracks/{name}/"
            if "field_K" not in track:
                track["field_K"] = np.full(track["shape"], track["initial_K"]).tolist()
            if "plastic" in track.get("elastic", {}):
                shape = (*track["shape"][:2], 2)
                track.setdefault("plastic_m", np.zeros(shape).tolist())
                for i,j,k in np.ndindex(*shape):
                    include(base+f"plastic_m/{i}/{j}/{k}", "plastic_m")
            for axis in range(2):
                include(base+f"centre_m/{axis}", "track_centre_m")
            for i,j,k in np.ndindex(*track["shape"]):
                include(base+f"field_K/{i}/{j}/{k}", "track_K")
        for key, servo in motion.get("servos", {}).items():
            if "winding" in servo.get("motor", {}):
                initial.setdefault("winding_J", {}).setdefault(key, 0.)
                include(prefix+"winding_J/"+key, "winding_J")
    if "controller" in motion:
        clock = motion["controller"]
        if "commands_N" not in initial:
            raise ValueError("give post-sample initial commands_N for full coordinates")
        for i in range(clock["delay_steps"]+1):
            for j in range(len(motion["servos"])):
                include(f"{prefix}commands_N/{i}/{j}", "commands_N")
        if clock.get("extra_delay_s"):
            for j in range(len(motion["servos"])):
                include(f"{prefix}held_N/{j}", "held_N")
    if set(units) != groups:
        raise ValueError("unused full scales")
    return scales


def solve(*, job, cycles, epsilon, scales=None, full_scales=None, event_times=False):
    """Perturb each physical initial coordinate once, then carry all state forward."""
    if type(cycles) is not int or cycles < 1 or not 0 < epsilon < np.inf:
        raise ValueError("give positive cycles and epsilon")
    if full_scales is not None:
        if scales is not None:
            raise ValueError("choose full_scales or selected scales")
        job = deepcopy(job)
        scales = _coordinates(job, full_scales)
    if job["mount"].get("preload") is not None and any(
            key.startswith("mount/thermal/") for key in scales or {}):
        raise ValueError("use an unpreloaded mount for thermal perturbations")
    if not scales or any(not 0 < value < np.inf for value in scales.values()):
        raise ValueError("give positive finite coordinate scales")
    if {"budget","checkpoint"} & job.keys():
        raise ValueError("use a fresh complete coupled job")
    fields = [_field(k) for k in scales]
    if len(set(fields)) != len(fields):
        raise ValueError("duplicate coordinates")
    units = np.array(list(scales.values()))

    def run(seed, size):
        case, ends, count = _case(job,cycles,seed,size)
        rows = _trajectory(case,ends,count,fields)[0]
        sample = np.array([[row["values"][f] for f in fields]
                           for row in rows if row["phase"] == count])
        sequence = [[event[0] for event in row["events"]] for row in rows]
        return sample/units, sequence, count, [[t for _,t in row["events"]] for row in rows]

    nominal, order, count, times = run({},0.)
    clocks = [[dict(time_s=t, identity=key, forward_s=[], backward_s=[])
               for key,t in zip(keys, row)] for keys,row in zip(order,times)]
    matched = np.ones(len(order),bool)
    left, right = [], []
    for path, scale in scales.items():
        low, minus, _, early = run({path:scale},-epsilon)
        high, plus, _, late = run({path:scale},epsilon)
        matched &= [a==b==c for a,b,c in zip(minus, order, plus, strict=True)]
        if event_times:
            for i in np.flatnonzero(np.logical_and.accumulate(matched)):
                for j, entry in enumerate(clocks[i]):
                    entry["forward_s"].append(float((late[i][j]-times[i][j])/epsilon))
                    entry["backward_s"].append(float((times[i][j]-early[i][j])/epsilon))
        left.append((nominal-low)/epsilon)
        right.append((high-nominal)/epsilon)
    history = np.logical_and.accumulate(matched)[count-1::count]
    outputs = []
    for cycle,(a,b,ok) in enumerate(zip(np.stack(left,-1),np.stack(right,-1),history),1):
        matrix = (a+b)/2
        row = dict(cycle=cycle, matched_event_history=bool(ok),
                   scaled_state=nominal[cycle-1].tolist(),
                   forward=b.tolist(),backward=a.tolist(),
                   directional_split=float(np.linalg.norm(a-b,2)), transition=None)
        if event_times:
            row["events"] = [event for clock in clocks[(cycle-1)*count:cycle*count]
                             for event in clock] if ok else None
        if ok:
            values = np.linalg.eigvals(matrix)
            gain = float(np.linalg.norm(matrix,2))
            row.update(transition=matrix.tolist(), eigenvalues=[[v.real.item(),v.imag.item()] for v in values],
                       spectral_radius=float(max(abs(values))), max_gain=gain,
                       gain_per_cycle=gain**(1/cycle))
        outputs.append(row)
    return dict(fields=fields, scales=units.tolist(), epsilon=epsilon, samples=outputs)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job", type=Path)
    print(json.dumps(solve(**project.loads(parser.parse_args().job.read_text())), allow_nan=False))
