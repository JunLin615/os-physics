"""Equilibrate an edited bonded solid, then excite it on its final grid."""
import numpy as np

from . import mesh_edits, mesh_project, partition_edit, solid, solid_pulse
from ._partition_step import bath_terms


def solve(history, segments, *, gauges=None, sparse_modes=None, pivot_m=(0., 0., 0.),
          viscous_s=None, geometric_stiffness=True):
    """Use named additive forces, continuing steady loads, heat and baths."""
    if not segments or any(set(s)-{"dt_s","base_m_s2","angular_rad_s2","force_N","power_W"}
                           for s in segments):
        raise ValueError("give pulse durations and optional base motion or named force_N")
    drives = {k for s in segments for k in s.get("force_N", {})}
    probes = {g["selection"] for g in (gauges or {}).values()}
    case = mesh_edits.compile_history(**history, gauge_patches=probes, drive_patches=drives)
    grid, anchors = mesh_project._resolve(**history["layers"][-1]["layer"])
    mesh = case["edits"][-1]["rebuilt"]
    cells = np.asarray(mesh["tetrahedra"])
    n = len(mesh["nodes_m"])
    result = partition_edit.sequence(**case)
    fields = result["history"][-1]["fields"]
    interfaces = history["layers"][-1].get("interfaces", history.get("interfaces", []))
    options, lookup, trace = {}, None, cells
    if len(set(mesh["cell_bodies"])) > 1 or interfaces:
        spec = dict(cell_bodies=mesh["cell_bodies"], cell_regions=mesh["cell_regions"],
                    interfaces=interfaces)
        partition = solid_pulse._Partition(mesh, **spec)
        options["partition"] = spec
        lookup, trace = partition.lookup, partition.trace
        values = {(b, m, j): t for b, group in fields.items() for m, field in group.items()
                  for j, t in zip(field["nodes"], field["temperature_K"])}
        temperature = np.array([values[tuple(key)] for key in partition.order])
    else:
        temperature = np.full(n, np.nan)
        for group in fields.values():
            for field in group.values():
                temperature[field["nodes"]] = field["temperature_K"]
    volumes = dict(mesh_project._volumes(grid))
    fixed = history["fixed_axes"]
    static = mesh_edits._loads(grid, anchors, fixed, history.get("force_N") or {},
                               history.get("power_W") or {}, volumes)
    materials = history["materials"]
    names = sorted(materials)
    structure = dict(nodes_m=mesh["nodes_m"], tetrahedra=mesh["tetrahedra"],
                     fixed=static["fixed"], frame=mesh["frame"],
                     material_ids=[names.index(k) for k in mesh["cell_regions"]],
                     materials=[materials[k] for k in names])
    datum = case["reference_K"]
    equilibrium = solid.solve(**structure, loads_N=static["loads_N"],
                              cell_mean_K=(temperature[trace].mean(axis=1)-datum).tolist())
    if type(geometric_stiffness) is not bool:
        raise ValueError("use boolean geometric_stiffness")
    if geometric_stiffness:
        structure["initial_stress"] = {k:equilibrium[k] for k in ("stress_Pa", "displacement_m")}
    if set(viscous_s or {})-set(names):
        raise ValueError("name viscous_s by material")
    structure["materials"] = [dict(materials[k], capacity_J_m3K=case["capacity_J_m3K"][k],
        conductivity_W_mK=history["conductivity_W_mK"][k], viscous_s=(viscous_s or {}).get(k,0.))
        for k in names]
    G, ambient = bath_terms(mesh, history.get("baths") or {}, lookup, len(temperature))
    power = np.zeros(len(temperature))
    np.add.at(power, trace, np.asarray(static["cell_power_W"])[:,None]/4)
    steps = []
    for segment in segments:
        step = dict(segment)
        extra = mesh_edits._loads(grid, anchors, fixed, step.pop("force_N", {}),
                                  step.pop("power_W", {}), volumes)
        watts = power.copy()
        np.add.at(watts, trace, np.asarray(extra["cell_power_W"])[:,None]/4)
        loads = np.add(static["loads_N"], extra["loads_N"])
        steps.append(dict(step, loads_N=loads.tolist(), power_W=watts.tolist()))
    pulse = dict(structure=structure, segments=steps, sparse_modes=sparse_modes,
                 initial=dict(relative_m=equilibrium["displacement_m"]), pivot_m=pivot_m,
                 thermal=dict(initial_K=temperature.tolist(), reference_K=datum,
                              bath_W_K=G.tolist(), bath_K=ambient.tolist(), **options))
    response = solid_pulse.solve(**pulse)
    output = dict(edits=result, equilibrium=equilibrium, pulse=pulse, response=response)
    if gauges:
        fields = dict(frame=mesh["frame"], times_s=[s["time_s"] for s in response["steps"]])
        for key in ("relative_m", "absolute_accel_m_s2", "relative_velocity_m_s"):
            fields[key] = [s["velocity_m_s" if key == "relative_velocity_m_s" else key]
                           for s in response["steps"]]
        output["gauges"] = mesh_project._gauges(dict(case=pulse, fields=fields), anchors, gauges)
    return output
