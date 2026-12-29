"""Replay registered MSH surface loads and named constraints on a rebuilt solid."""
from itertools import combinations

from . import gmsh, solve as model


def solve(frame, reference, rebuilt, panels, materials, conductivity_W_mK,
          fixed_axes, fixed_K, reference_K, observe, *, quadratic=False,
          require_full=True, tolerance_m=1e-10, coverage_tolerance=1e-10):
    """Resolve full planar supports and gauges, optionally clipping loaded faces."""
    before = gmsh.read(frame=frame, **reference)
    after = gmsh.read(frame=frame, **rebuilt)
    names = sorted(set(after["cell_regions"]))
    if set(names) != set(materials) or set(names) != set(conductivity_W_mK):
        raise ValueError("specify materials and conductivity_W_mK for each rebuilt region")
    limits = dict(tolerance_m=tolerance_m, coverage_tolerance=coverage_tolerance)
    controls = {}
    for group in sorted(set(fixed_axes) | set(fixed_K) | {observe}):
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
    return dict(case=case, result=model(case), controls=controls, coverage=mapped["coverage"])
