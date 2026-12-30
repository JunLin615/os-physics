"""Replay registered MSH surface loads and named constraints on a rebuilt solid."""
from itertools import combinations

from . import gmsh, solve as model


def solve(frame, reference, rebuilt, panels, materials, conductivity_W_mK,
          fixed_axes, fixed_K, reference_K, observe, *, quadratic=False,
          require_full=True, tolerance_m=1e-10, coverage_tolerance=1e-10, pulse=None):
    """Resolve full planar supports and gauges, optionally clipping loaded faces."""
    before = gmsh.read(frame=frame, **reference)
    after = gmsh.read(frame=frame, **rebuilt)
    names = sorted(set(after["cell_regions"]))
    if set(names) != set(materials) or set(names) != set(conductivity_W_mK):
        raise ValueError("specify materials and conductivity_W_mK for each rebuilt region")
    limits = dict(tolerance_m=tolerance_m, coverage_tolerance=coverage_tolerance)
    controls = {}
    groups = set(fixed_axes) | set(fixed_K) | {observe}
    sink = pulse.get("sink") if pulse is not None else None
    if sink is not None:
        if (not isinstance(sink, dict) or set(sink) != {"group", "h_W_m2K"}
                or not isinstance(sink["group"], str) or sink["group"] not in after["faces"]
                or type(sink["h_W_m2K"]) not in (int, float)
                or not 0 < sink["h_W_m2K"] < float("inf")):
            raise ValueError("sink needs a registered face group and positive h_W_m2K")
        groups.add(sink["group"])
    for group in sorted(groups):
        row = gmsh.compare_patch(before, after, group, **limits)
        if not row["within"]:
            raise ValueError(f"changed constraint or observation footprint on {group}")
        controls[group] = row
    mapped = gmsh.transfer_panels(before, after, panels, quadratic=quadratic,
                                  require_full=require_full, **limits)
    fixed, mids, temperatures = set(), set(), {}
    for group, axes in fixed_axes.items():
        if not axes or any(type(j) is not int or j not in (0, 1, 2) for j in axes):
            raise ValueError("specify fixed axes from 0, 1, 2 in the registered frame")
        for tri in after["faces"][group]:
            fixed.update(3*i+j for i in tri for j in axes)
            # Endpoints on different clamps do not fix an interior edge.
            mids.update((a, b, j) for a, b in combinations(sorted(tri), 2) for j in axes)
    for group, temperature in fixed_K.items():
        for i in after["node_sets"][group]:
            if temperatures.setdefault(str(i), temperature) != temperature:
                raise ValueError(f"conflicting fixed temperatures on {group}")
    structure = dict(frame=frame, nodes_m=after["nodes_m"], tetrahedra=after["tetrahedra"],
                     materials=[materials[k] for k in names], fixed=sorted(fixed),
                     material_ids=[names.index(k) for k in after["cell_regions"]],
                     **mapped["structure_loads"])
    if quadratic:
        structure["midpoint_axes"] = [list(edge) for edge in sorted(mids)]
    case = dict(kind="assembly", structure=structure, reference_K=reference_K,
                fixed_K=temperatures, conductivity_W_mK=[conductivity_W_mK[k] for k in names],
                observe=after["node_sets"][observe], absorption=None, triangles=[],
                additional_sources=mapped["additional_sources"],
                metadata=dict(material_names=names, node_tags=after["node_tags"],
                              cell_tags=after["cell_tags"]))
    output = dict(case=case, controls=controls, coverage=mapped["coverage"])
    if pulse is not None:
        _pulse(case, names, after["faces"][observe], **{k: v for k, v in pulse.items() if k != "sink"})
        if sink is not None:
            faces = after["faces"][sink["group"]]
            reserved = {tuple(sorted(t)) for key in set(fixed_K) | {observe}
                        for t in after["faces"][key]}
            if any(tuple(sorted(t)) in reserved for t in faces):
                raise ValueError("sink must be separate from observed and fixed temperature faces")
            case.setdefault("thermal_baths", []).append(dict(
                faces=faces, h_W_m2K=sink["h_W_m2K"], bath_K=reference_K))
    output["result"] = model(case)
    if pulse is not None and pulse.get("compare_capacity", False):
        from ._panel_history import compare
        output["continuous"], output["sensor_weights"] = compare(
            case, after["faces"][observe], pulse.get("alarm"),
            pulse.get("sensor"), pulse.get("probe_tau_s"), **limits)
        if pulse.get("loaded_probe") is not None:
            from ._panel_history import loaded
            output["loaded"] = loaded(case, after["faces"][observe], pulse["sensor"],
                                      pulse["loaded_probe"], pulse.get("alarm"), **limits)
    return output


def _pulse(case, names, faces, times_s, capacity_J_m3K, power_scale, compare_capacity=False,
           alarm=None, sensor=None, surface_h_W_m2K=None, probe_tau_s=None,
           loaded_probe=None):
    if loaded_probe is not None and (not isinstance(loaded_probe, dict) or sensor is None
                                     or not compare_capacity):
        raise ValueError("loaded_probe requires sensor and compare_capacity=true")
    if surface_h_W_m2K is not None:
        if type(surface_h_W_m2K) not in (int, float) or not 0 < surface_h_W_m2K < float("inf"):
            raise ValueError("give positive surface_h_W_m2K")
        case["thermal_baths"] = [dict(faces=faces, h_W_m2K=surface_h_W_m2K,
                                      bath_K=case["reference_K"])]
    if probe_tau_s is not None and (not compare_capacity or type(probe_tau_s) not in (int, float)
                                    or not 0 < probe_tau_s < float("inf")):
        raise ValueError("positive probe_tau_s requires compare_capacity=true")
    if sensor is not None and (not isinstance(sensor, dict) or set(sensor) != {"nodes_m", "faces"}
                               or not compare_capacity):
        raise ValueError("sensor requires an object and compare_capacity=true")
    if alarm is not None and (not isinstance(alarm, dict) or not compare_capacity):
        raise ValueError("alarm requires an object and compare_capacity=true")
    sources = case["additional_sources"]
    if (set(capacity_J_m3K) != set(names) or not sources or set(power_scale) != set(sources)
            or type(compare_capacity) is not bool):
        raise ValueError("give capacity per region and power_scale per heated group")
    if any(t != case["reference_K"] for t in case["fixed_K"].values()):
        raise ValueError("pulse requires a constant thermostat at reference_K")
    for name, source in sources.items():
        source["power_scale"] = power_scale[name]
        if source["power_scale"] is None:
            raise ValueError("provide explicit power_scale schedules")
    structure = case["structure"]
    case.update(times_s=times_s, initial_K=[case["reference_K"]]*len(structure["nodes_m"]),
                capacity_J_m3K=[capacity_J_m3K[name] for name in names],
                snapshot_indices=list(range(len(times_s))))
