"""Named independent P1 solids, staged preload and reversible face contact."""
from itertools import combinations

import numpy as np

from . import import_contact, ray_monitor, solid_pulse, surface_contact


def compile_pulse(mount, segments, *, stage, viscous_s=None, pivot_m=(0., 0., 0.),
                  sparse_modes=None):
    """Return the accepted mount and a standalone incremental pulse input."""
    if "pulse_export" in mount:
        raise ValueError("give segments separately from mount")
    if not segments or any(set(s)-{"dt_s", "loads", "heaters", "base_m_s2", "angular_rad_s2"}
                           for s in segments):
        raise ValueError("use named loads, heaters and base accelerations")
    changes = {name: dict(viscous_s=v) for name, v in (viscous_s or {}).items()}
    solved = import_contact.solve(**mount, pulse_export=dict(stage=stage, segments=[],
                                                            materials=changes))
    pulse = solved.pop("pulse")
    case = solved["case"]
    xyz = np.asarray(pulse["structure"]["nodes_m"])
    surfaces = {(name, group): (np.asarray(faces)+body["node_offset"]).tolist()
                for name, body in case["metadata"]["bodies"].items()
                for group, faces in body["faces"].items()}
    for segment in segments:
        drive = dict(segment)
        fields = import_contact._step(xyz, {}, surfaces, loads=drive.pop("loads", ()),
                                      heaters=drive.pop("heaters", ()))
        drive["loads_N"] = fields["loads_N"]
        if "extra_power_W" in fields:
            drive["power_W"] = fields["extra_power_W"]
        pulse["segments"].append(drive)
    if "baths" in case["thermal"]:
        pulse["thermal"]["baths"] = case["thermal"]["baths"]
    pulse.update(stops=dict(preload_faces=True), base_impulse=True,
                 sparse_modes=sparse_modes, pivot_m=pivot_m)
    return solved, pulse


def traces(pulse, pairs, response):
    """Sample each side with the very same overlap weights used for contact."""
    s, p = pulse["structure"], pulse["preload"]
    x = np.asarray(s["nodes_m"])
    projected = "projection" in p
    if projected:
        from ._follower_pulse import operators
        patch, _, normal, _, jump, _, shares = operators(x, p)
        if pairs != p["projection"]["pairs"]:
            raise ValueError("use the exported follower pair order")
    else:
        patch, _, normal, _, _, jump, _, _ = surface_contact._interfaces(
            x, s["tetrahedra"], p["patches"], True, s["frame"])
        shares = np.full(len(patch), .5)
    owners = {tuple(sorted(f)): i for i, cell in enumerate(s["tetrahedra"])
              for f in combinations(cell, 3)}
    offset = np.asarray(p["displacement_m"])
    result = []
    for i, pair in enumerate(pairs):
        ids = np.flatnonzero(patch == i)
        if not ids.size:
            if projected:
                continue
            raise ValueError("need initial positive overlap for each contact pair")
        rows = jump[ids]
        sides = {}
        for label, key, sign in (("a", "faces", 1), ("b", "other", -1)):
            if projected:
                samples = p["projection"]["samples"]
                side = slice(0,3) if sign == 1 else slice(3,6)
                nodes = np.unique([samples[j]["nodes"][side] for j in ids])
            else:
                nodes = np.unique(p["patches"][i][key])
            shape = sign * rows[:, nodes]
            cells = [owners[tuple(sorted(nodes[row.indices]))] for row in shape]
            sides[label] = (nodes, shape, cells, sign)
        history = []
        for step in response["steps"]:
            contact = step["stops"]
            def values(key):
                return np.asarray(contact[key])[ids]

            traction = values("pressure_Pa")[:, None]*normal[ids] + values("shear_Pa")
            transfer, slip = values("transferred_J"), values("slip_J")
            row = dict(time_s=step["time_s"], gap_m=values("gap_m").tolist(),
                       pressure_Pa=values("pressure_Pa").tolist(), slip_J=slip.tolist(),
                       closed_fraction=values("closed_fraction").tolist())
            for label, (nodes, shape, cells, sign) in sides.items():
                def sample(key):
                    return shape @ np.asarray(step[key])[nodes]

                share = shares[ids] if sign == 1 else 1-shares[ids]
                row[label] = dict(
                    temperature_K=sample("temperature_K").tolist(),
                    relative_m=sample("total_relative_m").tolist(),
                    inertial_m=(sample("inertial_m")+shape @ offset[nodes]).tolist(),
                    absolute_accel_m_s2=sample("absolute_accel_m_s2").tolist(),
                    stress_Pa=np.asarray(step["total_stress_Pa"])[cells].tolist(),
                    traction_Pa=(sign*traction).tolist(),
                    conducted_in_J=(-sign*transfer).tolist(), slip_heat_J=(slip*share).tolist())
            history.append(row)
        result.append(dict(**pair, sample_indices=ids.tolist(),
                           cells={k: v[2] for k, v in sides.items()}, history=history))
    return result


def solve(mount, segments, *, stage, viscous_s=None, pivot_m=(0., 0., 0.),
          sparse_modes=None, detector=None, restart=None):
    """Drive a selected thermal stage, optionally observing two inertial faces."""
    solved, pulse = compile_pulse(mount, segments, stage=stage, viscous_s=viscous_s,
                                  pivot_m=pivot_m, sparse_modes=sparse_modes)
    if restart is not None:
        pulse["restart"] = restart
    response = solid_pulse.solve(**pulse)
    pairs = solved["case"]["metadata"]["pairs"]
    result = dict(mount=solved, pulse=pulse, response=response,
                  interfaces=traces(pulse, pairs, response))
    if detector is not None:
        observed = response.get("inertial_observations", {})
        camera = dict(detector)
        for side in ("near", "far"):
            if camera.get(side) not in observed:
                raise ValueError("select two valid inertial observations for the detector")
            camera[side] = observed[camera[side]]
        result["detector"] = ray_monitor.solve(frame=mount["frame"], **camera)
    return result
