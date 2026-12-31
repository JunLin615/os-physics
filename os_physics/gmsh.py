"""Strict local MSH 2.2 ASCII subset for tagged linear tetrahedra."""
import argparse
from collections import Counter
from itertools import islice
import json
from pathlib import Path
import shlex
import sys

import numpy as np


def _place(x, local_frame, axes, origin_m):
    axes = np.asarray(axes, float)
    origin = np.asarray(origin_m, float)
    if (not isinstance(local_frame, str) or not local_frame.strip() or axes.shape != (3,3)
            or origin.shape != (3,) or not np.isfinite(origin).all() or not np.isfinite(axes).all()
            or not np.allclose(axes @ axes.T, np.eye(3), rtol=0, atol=1e-10)
            or np.linalg.det(axes) <= 0):
        raise ValueError("need local_frame, right-handed orthonormal row axes and xyz origin_m")
    return x @ axes + origin


def _patches(x, faces):
    result = {}
    for name, group in faces.items():
        a,b,c = x[group].transpose(1,0,2)
        vectors = np.cross(b-a, c-a)/2
        area = np.linalg.norm(vectors, axis=1)
        center = np.average((a+b+c)/3, weights=area, axis=0)
        # The three edge midpoints integrate every quadratic exactly.
        vertices = x[group]-center
        mid = (vertices+np.roll(vertices, 1, axis=1))/2
        covariance = np.einsum("n,nki,nkj->ij", area/area.sum(), mid, mid)/3
        if not np.isfinite(covariance).all():
            raise ValueError(f"unrepresentable area covariance for {name}")
        result[name] = dict(covariance_m2=covariance.tolist(), area_m2=float(area.sum()), centroid_m=center.tolist(),
                            outward_area_m2=vectors.sum(axis=0).tolist())
    return result


def _check(actual, centroid_m, area_m2, tolerance_m, tolerance_m2, outward_area_m2=None,
           covariance_m2=None, covariance_tolerance_m2=None):
    if not (0 <= tolerance_m < np.inf and 0 <= tolerance_m2 < np.inf and 0 < area_m2 < np.inf):
        raise ValueError("need positive expected area and finite nonnegative tolerances")
    if abs(actual["area_m2"]-area_m2) > tolerance_m2:
        return False
    for key, vector, tol in (("centroid_m", centroid_m, tolerance_m),
                             ("outward_area_m2", outward_area_m2, tolerance_m2)):
        if key == "outward_area_m2" and vector is None:
            continue
        expected = np.asarray(vector, float)
        if (expected.shape != (3,) or not np.isfinite(expected).all()
                or np.linalg.norm(expected-actual[key]) > tol):
            return False
    if (covariance_m2 is None) != (covariance_tolerance_m2 is None):
        raise ValueError("supply both area covariance and its absolute tolerance")
    if covariance_m2 is not None:
        target = np.asarray(covariance_m2, float)
        if (target.shape != (3, 3) or not np.isfinite(target).all()
                or not 0 <= covariance_tolerance_m2 < np.inf):
            raise ValueError("need finite 3x3 area covariance and nonnegative tolerance")
        if np.linalg.norm(target-actual["covariance_m2"]) > covariance_tolerance_m2:
            return False
    return True


def refine(text, frame, length_m, placement=None, expected=None):
    """Conforming edge bisection on every P1 tetrahedron and tagged triangle.

    Keep physical and elementary tags. Return a fresh MSH text, child to
    parent element tags and midpoint to endpoint tags. No field transfer.
    """
    coarse = read(text,frame,length_m,placement,expected)
    lines = [s.strip() for s in text.splitlines() if s.strip()]
    def section(name):
        return lines[lines.index("$"+name)+2:lines.index("$End"+name)]
    points = {}
    for row in section("Nodes"):
        tag,*xyz = row.split()
        points[int(tag)] = np.array(xyz,float)
    edges,parents = {},{}
    new = max(points)+1

    def mid(i,j):
        edge = tuple(sorted((i,j)))
        if edge not in edges:
            key = new+len(edges)
            edges[edge] = key
            points[key] = .5*points[i]+.5*points[j]
        return edges[edge]

    rows = [list(map(int,r.split())) for r in section("Elements")]
    start = max(row[0] for row in rows)+1
    elements = []
    for parent,kind,n,*data in rows:
        tags = data[:n]
        a,b,c,*tail = data[n:]
        ab,bc,ca = mid(a,b),mid(b,c),mid(c,a)
        if kind==2:
            parts = [[a,ab,ca],[b,bc,ab],[c,ca,bc],[ab,bc,ca]]
        else:
            d, = tail
            ad,bd,cd = mid(a,d),mid(b,d),mid(c,d)
            parts = [[a,ab,ca,ad],[b,ab,bc,bd],[c,ca,bc,cd],[d,ad,bd,cd]]
            # Split the central octahedron along its shortest opposite pair.
            axes = [(ab,cd,[ca,ad,bd,bc]),(ca,bd,[ab,ad,cd,bc]),(ad,bc,[ab,ca,cd,bd])]
            u,v,ring = min(axes,key=lambda p:np.linalg.norm(points[p[0]]-points[p[1]]))
            parts.extend([u,v,i,j] for i,j in zip(ring,ring[1:]+ring[:1]))
            for cell in parts:
                if np.linalg.det([points[i]-points[cell[0]] for i in cell[1:]])<0:
                    cell[1],cell[2] = cell[2],cell[1]
        for part in parts:
            key = start+len(elements)
            parents[str(key)] = parent
            elements.append(" ".join(map(str,[key,kind,n,*tags,*part])))
    vertices = [" ".join([str(i),*(format(v,".17g") for v in p)]) for i,p in points.items()]
    names = section("PhysicalNames")
    result = "\n".join(["$MeshFormat","2.2 0 8","$EndMeshFormat","$PhysicalNames",str(len(names)),
                       *names,"$EndPhysicalNames","$Nodes",str(len(vertices)),*vertices,"$EndNodes",
                       "$Elements",str(len(elements)),*elements,"$EndElements",""])
    fine = read(result,frame,length_m,placement,expected)
    return dict(text=result,parents=parents,midpoints={str(v):list(k) for k,v in edges.items()},
                before=coarse["patches"],after=fine["patches"])


def read(text, frame, length_m, placement=None, expected=None):
    """Return SI geometry, original numbering, regions and outward boundary groups."""
    if not isinstance(frame, str) or not frame.strip() or not 0 < length_m < np.inf:
        raise ValueError("give a named frame and positive metres per coordinate unit")
    lines = iter(line.strip() for line in text.splitlines() if line.strip())
    sections = {}
    for header in lines:
        if header not in ("$MeshFormat", "$Nodes", "$Elements", "$PhysicalNames") or header in sections:
            raise ValueError(f"unexpected section {header}, export a mesh without extra fields")
        count = 1 if header == "$MeshFormat" else int(next(lines, ""))
        sections[header] = list(islice(lines, max(0, count)))
        if count < 1 or len(sections[header]) != count or next(lines, "") != "$End"+header[1:]:
            raise ValueError(f"invalid {header} length or end marker")
    if len(sections) != 4 or sections["$MeshFormat"][0].split() != ["2.2", "0", "8"]:
        raise ValueError("require ASCII MSH 2.2 with physical names, nodes and elements")
    names = {}
    for row in sections["$PhysicalNames"]:
        dim, tag, name = shlex.split(row)
        key = int(dim), int(tag)
        if (key[0] not in (2, 3) or key[1] <= 0 or key in names
                or not name.strip() or name in names.values()):
            raise ValueError("need unique named surface and volume groups")
        names[key] = name
    index, points = {}, []
    for row in sections["$Nodes"]:
        tag, a, b, c = row.split()
        node = int(tag)
        if node < 1 or node in index:
            raise ValueError("need distinct positive node tags")
        index[node] = len(points)
        points.append([a, b, c])
    x = np.asarray(points, float)*length_m
    if placement is not None:
        x = _place(x, **placement)
    if not np.isfinite(x).all():
        raise ValueError("nonfinite mesh coordinates")
    elements, cells, cell_tags, regions, faces = set(), [], [], [], {}
    for row in sections["$Elements"]:
        tag, kind, count, *data = map(int, row.split())
        if tag <= 0 or tag in elements or kind not in (2, 4) or count not in (1, 2):
            raise ValueError("use unique linear triangle/tetrahedron elements with one or two tags")
        elements.add(tag)
        dim = 2 if kind == 2 else 3
        key = dim, data[0]
        nodes = data[count:]
        if (key not in names or len(nodes) != dim+1 or len(set(nodes)) != len(nodes)
                or not all(i in index for i in nodes)):
            raise ValueError(f"invalid physical group or connectivity at element {tag}")
        ids = [index[i] for i in nodes]
        if dim == 2:
            faces.setdefault(names[key], []).append(ids)
        else:
            cells.append(ids)
            cell_tags.append(tag)
            regions.append(names[key])
    if not cells or len(np.unique(cells)) != len(x) or set(names.values()) != set(regions)|set(faces):
        raise ValueError("all nodes and named groups must be used by this solid mesh")
    return _registered(x, cells, regions, faces, frame, length_m, placement,
                       expected, list(index), cell_tags)


def _registered(x, cells, regions, faces, frame, length_m, placement,
                expected, node_tags, cell_tags):
    """Check connectivity and orient an owned copy of the tagged triangles."""
    tips = {}
    for tag, cell in zip(cell_tags, cells):
        p = x[cell]
        det = np.linalg.det(p[1:]-p[0])
        if not np.isfinite(det) or det <= 0:
            raise ValueError(f"nonpositive tetrahedron {tag}, check winding and scale")
        for i, tip in enumerate(cell):
            key = tuple(sorted(cell[:i]+cell[i+1:]))
            if key in tips:
                a, b, c = x[list(key)]
                n = np.cross(b-a, c-a)
                if tips[key] is None or np.sign(n @ (x[tip]-a)) == np.sign(n @ (x[tips[key]]-a)):
                    raise ValueError("nonmanifold or folded tetrahedral face")
                tips[key] = None
            else:
                tips[key] = tip
    for group in faces.values():
        for face in group:
            tip = tips.pop(tuple(sorted(face)), None)
            if tip is None:
                raise ValueError("surface elements must be unique exterior triangles")
            a,b,c = x[face]
            if np.cross(b-a, c-a) @ (x[tip]-a) > 0:
                face.reverse()
    patches = _patches(x, faces)
    if expected is not None:
        for name, spec in expected.items():
            if name not in patches or not _check(patches[name], **spec):
                raise ValueError(f"check group {name}, resolved {patches.get(name)}")
    return dict(frame=frame, length_m=length_m, nodes_m=x.tolist(), tetrahedra=cells,
                placement=placement, patches=patches,
                node_tags=node_tags, cell_tags=cell_tags, cell_regions=regions,
                region_counts=dict(Counter(regions)), faces=faces,
                node_sets={key: np.unique(group).tolist() for key, group in faces.items()},
                unlabelled_faces=sum(i is not None for i in tips.values()))


def solid_case(mesh, materials, supports, pressure_Pa, source, order=1):
    """Build a replayable static case from a registered read() result."""
    from itertools import combinations
    if not isinstance(source,str) or not source.strip() or set(materials) != set(mesh["cell_regions"]):
        raise ValueError("give source and material per physical volume name")
    placement = mesh["placement"]
    rollers, names, tractions = [], [], []
    stops, stop_names = [], []
    edges = {tuple(sorted(pair)) for cell in mesh["tetrahedra"]
             for pair in combinations(cell,2)} if order == 2 else set()
    for support in supports:
        if not isinstance(support,dict) or set(support)-{"patch","normal","frame","travel_m","stiffness_N_m3","gap_m","subdivisions"}:
            raise ValueError("invalid support")
        patch = support.get("patch")
        if patch not in mesh["faces"]:
            raise ValueError(f"unknown support patch {patch}")
        normal = np.array(support.get("normal"),float)
        frame = support.get("frame")
        if normal.shape != (3,):
            raise ValueError("give xyz normal")
        if placement and placement["local_frame"] == mesh["frame"]:
            raise ValueError("distinguish local and target frame names")
        if placement and frame == placement["local_frame"]:
            normal = normal @ placement["axes"]
        elif frame != mesh["frame"]:
            raise ValueError("unknown support frame")
        if "stiffness_N_m3" in support:
            if "travel_m" in support:
                raise ValueError("elastic stops require a stationary reference")
            options = {k:support[k] for k in ("stiffness_N_m3","gap_m","subdivisions") if k in support}
            stops.append(dict(faces=mesh["faces"][patch],normal=normal.tolist(),**options))
            stop_names.append(patch)
            continue
        if "gap_m" in support or "subdivisions" in support:
            raise ValueError("clearance or subdivision requires stiffness_N_m3")
        vertices = mesh["node_sets"][patch]
        if edges:
            selected = set(vertices)
            surface = {tuple(sorted(pair)) for face in mesh["faces"][patch]
                       for pair in combinations(face,2)}
            if any(a in selected and b in selected for a,b in edges-surface):
                raise ValueError(f"quadratic support {patch} would constrain off-patch edges")
        rollers.append(dict(vertices=vertices,normal=normal.tolist(),travel_m=support.get("travel_m",0)))
        names.append(patch)
    for patch,value in pressure_Pa.items():
        if patch not in mesh["faces"]:
            raise ValueError(f"unknown pressure patch {patch}")
        tractions.extend([face,dict(pressure_Pa=value)] for face in mesh["faces"][patch])
    ids = {name:i for i,name in enumerate(materials)}
    case = dict(kind="solid",frame=mesh["frame"],nodes_m=mesh["nodes_m"],order=order,
                tetrahedra=mesh["tetrahedra"],materials=list(materials.values()),
                material_ids=[ids[name] for name in mesh["cell_regions"]],
                fixed=[],rollers=rollers,tractions=tractions,
                metadata=dict(source=source,roller_patches=names,material_names=list(ids),
                              **{k:mesh[k] for k in ("node_tags","cell_tags","length_m","placement","patches")}))

    if stops:
        case["stops"] = stops
        case["metadata"]["stop_patches"] = stop_names
    return case


def compare_patch(reference, rebuilt, patch, *, flux_W_m2=None, traction_Pa=None,
                  quadratic=False, tolerance_m=1e-10,
                  coverage_tolerance=1e-10):
    """Compare coplanar outward footprints and transfer reference P1 loads."""
    from .overlap import solve
    if reference["frame"] != rebuilt["frame"]:
        raise ValueError("register both meshes in the same frame")

    def compact(mesh):
        if patch not in mesh["faces"]:
            raise ValueError(f"missing patch {patch}")
        faces = np.asarray(mesh["faces"][patch])
        indices = np.unique(faces)
        return indices, dict(nodes_m=np.asarray(mesh["nodes_m"])[indices],
                             triangles=np.searchsorted(indices, faces))

    old, a = compact(reference)
    new, b = compact(rebuilt)
    # Overlap treats the two faces as opposing, while here both outward
    # normals must agree. Reverse only the temporary compact copy.
    b["triangles"] = b["triangles"][:, ::-1]
    if flux_W_m2 is not None:
        flux = np.asarray(flux_W_m2, float)
        if flux.shape != (len(reference["nodes_m"]),) or not np.isfinite(flux).all():
            raise ValueError("supply one finite flux per reference mesh node")
        flux_W_m2 = flux[old]
    if traction_Pa is not None:
        traction = np.asarray(traction_Pa, float)
        if traction.shape != (len(reference["nodes_m"]), 3) or not np.isfinite(traction).all():
            raise ValueError("supply one finite traction vector per reference mesh node")
        traction_Pa = traction[old]
    overlap = solve(reference["frame"], a, b, flux_W_m2=flux_W_m2, traction_Pa=traction_Pa,
                    tolerance_m=tolerance_m, coverage_tolerance=coverage_tolerance,
                    require_full=False, quadratic_b=quadratic)
    before, after = overlap["a"], overlap["b"]
    result = dict(frame=reference["frame"], patch=patch, common_m2=overlap["area_m2"],
                  plane_error_m=overlap["plane_error_m"], coverage_tolerance=coverage_tolerance,
                  reference_only_m2=before["uncovered_m2"], rebuilt_only_m2=after["uncovered_m2"],
                  reference_faces=before["uncovered_faces"], rebuilt_faces=after["uncovered_faces"],
                  within=not (before["uncovered_faces"] or after["uncovered_faces"]))
    if flux_W_m2 is None and traction_Pa is None:
        return result
    result["rebuilt_node_tags"] = np.asarray(rebuilt["node_tags"])[new].tolist()
    # Independent full-patch integral in the same projected plane as overlap.
    ids = a["triangles"]
    x = a["nodes_m"][ids]
    area = np.cross(x[:, 1]-x[:, 0], x[:, 2]-x[:, 0]) @ overlap["normal_a"]/2
    if traction_Pa is not None:
        t = traction_Pa[ids]
        # Integral of N_i N_j = area * (1 + delta_ij) / 12.
        nodal = area[:, None, None]*(t+t.sum(axis=1, keepdims=True))/12
        moment = np.cross(x, nodal).sum(axis=(0, 1))
        result.update(reference_force_N=nodal.sum(axis=(0, 1)).tolist(),
                      reference_moment_Nm=moment.tolist(),
                      rebuilt_loads_N=after["loads_N"], rebuilt_moment_Nm=after["moment_Nm"],
                      uncovered_force_N=before["uncovered_force_N"],
                      uncovered_force_bound_N=before["uncovered_force_bound_N"],
                      uncovered_moment_Nm=(moment+before["moment_Nm"]).tolist(),
                      balance_N=overlap["balance_N"], balance_Nm=overlap["balance_Nm"])
    if quadratic:
        result.update(rebuilt_quadratic_loads_N=after["quadratic_loads_N"],
                      rebuilt_midpoint_loads_N=[[new[pair].tolist(), load]
                                                for pair, load in after["midpoint_loads_N"]])
    if flux_W_m2 is not None:
        result.update(reference_power_W=float(area @ flux_W_m2[ids].mean(axis=1)),
                      rebuilt_power_W=after["power_W"], uncovered_W=before["uncovered_W"],
                      uncovered_bound_W=before["uncovered_bound_W"], balance_W=overlap["balance_W"])
    return result


def transfer_panels(reference, rebuilt, panels, *, quadratic=False, require_full=True,
                    tolerance_m=1e-10, coverage_tolerance=1e-10):
    """Accumulate registered planar patches, allowing a jump across each fold."""
    if not panels or type(require_full) is not bool or type(quadratic) is not bool:
        raise ValueError("supply panels and boolean transfer options")
    n = len(rebuilt["nodes_m"])
    tags = rebuilt["node_tags"]
    index = {tag: i for i, tag in enumerate(tags)}
    if len(tags) != n or len(index) != n:
        raise ValueError("expected unique rebuilt node tags")
    for mesh in (reference, rebuilt):
        seen = set()
        for name in panels:
            if name not in mesh["faces"]:
                raise ValueError(f"missing patch {name}")
            for face in mesh["faces"][name]:
                key = tuple(sorted(face))
                if key in seen:
                    raise ValueError(f"repeated triangle on {name}")
                seen.add(key)

    forces = np.zeros((n, 3))
    edges = {}
    sources = {}
    audits = {}
    for name, fields in panels.items():
        if not fields or set(fields)-{"flux_W_m2", "traction_Pa"} or any(
                v is None for v in fields.values()):
            raise ValueError(f"expected flux_W_m2 or traction_Pa on {name}")
        mechanical = "traction_Pa" in fields
        row = compare_patch(reference, rebuilt, name, **fields,
                            quadratic=quadratic and mechanical,
                            tolerance_m=tolerance_m, coverage_tolerance=coverage_tolerance)
        audits[name] = row
        if require_full and not row["within"]:
            raise ValueError(f"incomplete coverage on {name}")
        nodes = [index[tag] for tag in row["rebuilt_node_tags"]]
        if mechanical:
            forces[nodes] += row["rebuilt_quadratic_loads_N" if quadratic else "rebuilt_loads_N"]
            for pair, load in row.get("rebuilt_midpoint_loads_N", []):
                edge = tuple(sorted(pair))
                edges[edge] = edges.get(edge, np.zeros(3)) + load
        if "flux_W_m2" in fields:
            power = np.zeros(n)
            power[nodes] = row["rebuilt_power_W"]
            sources[name] = dict(integrated_surface=dict(source=f"registered panel {name}",
                faces=np.asarray(rebuilt["faces"][name]).tolist(), nodal_power_W=power.tolist()))
    return dict(structure_loads=dict(order=2 if quadratic else 1, loads_N=forces.tolist(),
                midpoint_loads_N=[[list(pair), force.tolist()] for pair, force in sorted(edges.items())]),
                additional_sources=sources, coverage=audits)


def _dynamic_case(geometry, structure, source, spec, *, allow_base=False):
    """Integrate piecewise uniform P1 patch loads at knots or in quadrature."""
    from inspect import signature
    from . import base_response
    from .frame import _array

    if not isinstance(spec, dict) or ("times_s" in spec) == ("drive_Hz" in spec):
        raise ValueError("dynamic requires either times_s or drive_Hz")
    settings = spec.copy()
    if settings.keys() & {"structure", "source", "nodal_loads"}:
        raise ValueError("dynamic structure, source and nodal_loads come from import_solid")
    transient = "times_s" in settings
    groups = settings.pop("support_groups", None)
    if groups is not None:
        if ("support_nodes" in settings or not isinstance(groups, list) or not groups
                or any(group not in geometry["faces"] for group in groups)):
            raise ValueError("give known support_groups instead of support_nodes")
        settings["support_nodes"] = sorted({i for g in groups for i in geometry["node_sets"][g]})
    if transient:
        grid = np.asarray(settings["times_s"], float)
        if (grid.ndim != 1 or len(grid) < 2 or grid[0] != 0 or not np.isfinite(grid).all()
                or np.any(np.diff(grid) <= 0)):
            raise ValueError("times_s must start at zero and increase strictly")
        size = len(grid)
        solver = base_response.sparse_history if "observe" in settings else base_response.history
    else:
        settings.setdefault("base_m_s2", [0., 0., 0.])
        size = 2
        solver = base_response.sparse_sweep if "observe" in settings else base_response.sweep

    values = {}
    for kind, shape in (("pressure", ()), ("traction", (3,))):
        parts = ("_Pa",) if transient else ("_Pa", "_imag_Pa")
        for j, suffix in enumerate(parts):
            key = kind + suffix
            table = settings.pop(key, {})
            if not isinstance(table, dict):
                raise ValueError(f"dynamic {key} must map patch names to values")
            for group, value in table.items():
                if group not in geometry["faces"]:
                    raise ValueError(f"unknown dynamic patch {group}")
                if group not in values:
                    values[group] = kind, np.zeros((size, *shape))
                label, array = values[group]
                if label != kind:
                    raise ValueError("choose pressure or traction per dynamic patch")
                if transient:
                    array[:] = _array(value, array.shape, key)
                else:
                    array[j] = _array(value, shape, key)
    if not values:
        if allow_base and spec.keys() & {"base_m_s2", "base_imag_m_s2", "acceleration_logs"}:
            case = dict(structure=structure, source=source, **settings)
            signature(solver).bind(**case)
            return case, {}
        raise ValueError("give at least one dynamic pressure or traction patch")

    xyz = np.asarray(structure["nodes_m"], float)
    ids = sorted({i for group in values for i in geometry["node_sets"][group]})
    index = {node: i for i, node in enumerate(ids)}
    forces = np.zeros((size, len(ids), 3))
    for group, (kind, array) in values.items():
        for face in geometry["faces"][group]:
            a, b, c = xyz[face]
            # Integral of each linear shape is one third the triangle area.
            area = np.cross(b-a, c-a)/6
            vector = -array[:, None]*area if kind == "pressure" else array*np.linalg.norm(area)
            for i in face:
                forces[:, index[i]] += vector
    total = forces.sum(axis=1)
    moment = np.cross(xyz[ids], forces).sum(axis=1)
    if not np.isfinite(forces).all() or not np.isfinite([total, moment]).all():
        raise ValueError("nonfinite dynamic load or moment")
    if transient:
        loads = dict(nodes=ids, forces_N=forces.tolist())
        audit = dict(resultant_N=total.tolist(), moment_Nm=moment.tolist())
    else:
        loads = dict(nodes=ids, forces_N=forces[0].tolist(), forces_imag_N=forces[1].tolist())
        audit = dict(resultant_real_N=total[0].tolist(), resultant_imag_N=total[1].tolist(),
                     moment_real_Nm=moment[0].tolist(), moment_imag_Nm=moment[1].tolist())
    case = dict(structure=structure, source=source, nodal_loads=loads, **settings)
    signature(solver).bind(**case)
    return case, audit


def import_solid(*, mesh, materials, source, fixed_axes, pressure_Pa=None, traction_Pa=None,
                 gravity_m_s2=(0, 0, 0), supports=(), order=1, free_modes=None, dynamic=None):
    """Resolve named groups into static, unloaded modal and forced vibration cases."""
    from itertools import combinations

    if type(order) is not int or order not in (1, 2):
        raise ValueError("order must be 1 or 2")
    if not isinstance(fixed_axes, dict) or not isinstance(mesh, dict):
        raise ValueError("supply mesh and fixed_axes objects")
    geometry = read(**mesh)
    pressure = {} if pressure_Pa is None else pressure_Pa
    traction = {} if traction_Pa is None else traction_Pa
    if not isinstance(pressure, dict) or not isinstance(traction, dict):
        raise ValueError("specify pressures and tractions by physical group")
    for group, value in pressure.items():
        if type(value) not in (float, int) or not np.isfinite(value):
            raise ValueError(f"give one finite pressure_Pa for {group}")
    if set(pressure) & set(traction):
        raise ValueError("choose pressure or vector traction per group")
    case = solid_case(geometry, materials, supports, pressure, source, order)
    for group, vector in traction.items():
        if group not in geometry["faces"]:
            raise ValueError(f"unknown traction patch {group}")
        if (not isinstance(vector, (list, tuple)) or len(vector) != 3
                or any(type(x) not in (float, int) or not np.isfinite(x) for x in vector)):
            raise ValueError(f"give one xyz traction_Pa for {group}")
        case["tractions"].extend([face, vector] for face in geometry["faces"][group])
    fixed, mids = set(), set()
    for group, axes in fixed_axes.items():
        if group not in geometry["faces"]:
            raise ValueError(f"unknown fixed patch {group}")
        if (not isinstance(axes, list) or not axes or any(type(j) is not int or j not in range(3)
                                                         for j in axes) or len(set(axes)) != len(axes)):
            raise ValueError(f"give unique fixed axes 0, 1 or 2 for {group}")
        fixed.update(3*i+j for i in geometry["node_sets"][group] for j in axes)
        for face in geometry["faces"][group]:
            mids.update((a, b, j) for a, b in combinations(sorted(face), 2) for j in axes)
    case.update(fixed=sorted(fixed), gravity_m_s2=gravity_m_s2)
    if order == 2:
        case["midpoint_axes"] = [list(item) for item in sorted(mids)]
    case["metadata"].update(fixed_axes=fixed_axes, pressure_Pa=pressure, traction_Pa=traction)
    result = dict(case=case, faces=geometry["faces"], node_sets=geometry["node_sets"],
                  unlabelled_faces=geometry["unlabelled_faces"])
    if free_modes is not None:
        if supports or order != 1:
            raise ValueError("free_modes requires linear elements and fixed_axes supports only")
        if type(free_modes) is not int or not 1 <= free_modes <= 3*len(geometry["nodes_m"])-len(fixed):
            raise ValueError("choose a positive free_modes count within the free DOFs")
        modal = {k: case[k] for k in ("frame", "nodes_m", "tetrahedra", "materials",
                                      "material_ids", "fixed")}
        result["unloaded"] = dict(kind="solid_modes", modes=free_modes, **modal,
                                  metadata=dict(source=source, fixed_axes=fixed_axes,
                                                **{k: case["metadata"][k] for k in
                                                   ("node_tags", "cell_tags", "material_names",
                                                    "placement", "length_m", "patches")}))
    if dynamic is not None:
        if supports or order != 1:
            raise ValueError("dynamic requires linear elements and fixed_axes supports only")
        structure = {k: case[k] for k in ("frame", "nodes_m", "tetrahedra", "materials",
                                            "material_ids", "fixed")}
        result["dynamic"], result["dynamic_loads"] = _dynamic_case(geometry, structure, source, dynamic)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mesh", type=Path)
    parser.add_argument("--frame", required=True)
    parser.add_argument("--length-m", type=float, required=True)
    parser.add_argument("--registration", type=Path, help="JSON with placement and/or expected")
    parser.add_argument("--compare", type=Path, help="previous registered mesh JSON")
    parser.add_argument("--patch", help="coplanar surface group to compare")
    parser.add_argument("--loads", type=Path, help="reference nodal flux_W_m2 and/or traction_Pa JSON")
    args = parser.parse_args()
    if args.loads and args.compare is None:
        parser.error("--loads requires --compare and --patch")
    if (args.compare is None) != (args.patch is None):
        parser.error("use --compare and --patch together")
    try:
        from .project import loads
        extra = loads(args.registration.read_text(encoding="utf8")) if args.registration else {}
        result = read(args.mesh.read_text(encoding="utf8"), args.frame, args.length_m, **extra)
        if args.compare is not None:
            fields = loads(args.loads.read_text(encoding="utf8")) if args.loads else {}
            if args.loads and (not isinstance(fields, dict) or not fields
                               or fields.keys() - {"flux_W_m2", "traction_Pa"}
                               or any(v is None for v in fields.values())):
                raise ValueError("provide reference flux_W_m2 and/or traction_Pa")
            result = compare_patch(loads(args.compare.read_text(encoding="utf8")), result,
                                   args.patch, **fields)
        print(json.dumps(result, allow_nan=False))
    except (OSError, ValueError, KeyError, IndexError, TypeError, AttributeError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    sys.exit(main())
