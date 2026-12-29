"""Legacy ASCII VTK export of solid and assembly tetrahedra."""

import argparse
from io import StringIO
import json
from pathlib import Path

import numpy as np

from . import solve
from .project import loads


def _array(values, shape, name):
    a = np.asarray(values, dtype=float)
    if a.shape != shape or not np.isfinite(a).all():
        raise ValueError(f"{name} needs finite data with shape {shape}")
    return a


def _quadratic_cells(cells, n, edges):
    # vtkQuadraticTetra local edge order differs from solver enumeration.
    order = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))
    if edges.ndim != 2 or edges.shape[1] != 2 or edges.dtype.kind not in "iu":
        raise ValueError("mid_edges must contain corner index pairs")
    ids = {tuple(sorted(pair)): n+i for i, pair in enumerate(edges)}
    local = [[tuple(sorted((cell[i], cell[j]))) for i, j in order] for cell in cells]
    if len(ids) != len(edges) or ids.keys() != {pair for row in local for pair in row}:
        raise ValueError("mid_edges must cover each mesh edge exactly once")
    return np.column_stack((cells, [[ids[pair] for pair in row] for row in local]))


def write_vtk(path, case, result=None, *, display_scale=0.0, snapshot_index=None):
    """Write a new VTK file, solving case if no corresponding result is supplied."""
    kind = case.get("kind")
    if kind not in ("solid", "assembly", "parts"):
        raise ValueError("export requires a solid, assembly or parts case")
    if not np.isfinite(display_scale) or display_scale < 0:
        raise ValueError("display_scale must be finite and nonnegative")
    if snapshot_index is not None and (type(snapshot_index) is not int or snapshot_index<0):
        raise ValueError("snapshot_index requires a nonnegative time index")
    if result is None:
        if snapshot_index is not None:
            if kind=="parts" and case.get("thermal"):
                case = dict(case,thermal=dict(case["thermal"],snapshot_indices=[snapshot_index]))
            elif kind=="assembly":
                case = dict(case,snapshot_indices=[snapshot_index])
        result = solve(case)
    labels = None
    if kind=="parts":
        if result.get("kind")!="parts" or case["frame"]!=result["case"].get("frame",
                result["case"].get("structure",{}).get("frame")):
            raise ValueError("result kind and frame must match parts case")
        labels = result["cell_parts"]
        metadata = dict(case.get("metadata",{}))
        metadata.update(source=case["source"],part_names=list(case["parts"]))
        case = dict(result["case"],metadata=metadata)
        kind,result = case["kind"],result["fields"]
    if snapshot_index is not None:
        matches = [r for r in result.get("snapshots",[]) if r["index"]==snapshot_index]
        if kind!="assembly" or len(matches)!=1:
            raise ValueError("request a saved thermal snapshot_index")
        state = matches[0]
        result = dict(result,structure=state["structure"],flux_W_m2=state["flux_W_m2"],
                      temperature_K=result["history_K"][snapshot_index])
    mesh = case["structure"] if kind == "assembly" else case
    solid = result["structure"] if kind == "assembly" else result
    if result.get("kind", kind) != kind or solid["frame"] != mesh["frame"]:
        raise ValueError("result kind and frame must match case")
    n = len(mesh["nodes_m"])
    m = len(mesh["tetrahedra"])
    nodes = _array(mesh["nodes_m"], (n, 3), "nodes_m")
    cells = np.asarray(mesh["tetrahedra"])
    if (not m or cells.shape != (m, 4) or cells.dtype.kind not in "iu"
            or cells.min() < 0 or cells.max() >= n):
        raise ValueError("provide valid tetrahedron indices")
    u = _array(solid["displacement_m"], (n, 3), "displacement_m")
    deformed = _array(solid["deformed_m"], (n, 3), "deformed_m")
    if not np.allclose(nodes + u, deformed, rtol=1e-13, atol=0):
        raise ValueError("result geometry does not match case")
    reaction = _array(solid["reaction_N"], (n, 3), "reaction_N")
    order = mesh.get("order", 1)
    if order not in (1, 2) or (order == 2) != ("mid_edges" in solid):
        raise ValueError("result order must match case")
    corners = n
    if order == 2:
        edges = np.asarray(solid["mid_edges"])
        cells = _quadratic_cells(cells, n, edges)
        size = (len(edges), 3)
        nodes = np.vstack((nodes, nodes[edges].mean(axis=1)))
        u = np.vstack((u, _array(solid["mid_displacement_m"], size, "mid_displacement_m")))
        reaction = np.vstack((reaction, _array(solid["mid_reaction_N"], size, "mid_reaction_N")))
        deformed = nodes + u
        n = len(nodes)

    def thermal_field(values, name, integrated=False):
        a = _array(values, (corners,), name)
        if order == 2:
            # Thermal solve remains linear. Integrated watts only act on corners.
            mids = np.zeros(len(edges)) if integrated else a[edges].mean(axis=1)
            a = np.concatenate((a, mids))
        return a

    stress = _array(solid["stress_Pa"], (m, 6), "stress_Pa")
    tensor = stress[:, [0, 3, 5, 3, 1, 4, 5, 4, 2]].reshape(-1, 3)
    geometry = _array(nodes + display_scale * u, (n, 3), "display geometry")
    info = dict(kind=kind, order=order, frame=mesh["frame"], display_scale=float(display_scale),
                metadata=case.get("metadata", {}))
    if kind == "assembly":
        info.update(source=result["projection"]["source"], reference_K=case["reference_K"])
        if snapshot_index is not None:
            info.update(time_s=state["time_s"],snapshot_index=snapshot_index)
        if "additional_projections" in result:
            info["additional_sources"] = {k:v["source"] for k,v in result["additional_projections"].items()}
            if snapshot_index is None:
                info["source_W"] = result["source_W"]
            elif snapshot_index:
                dt = state["time_s"]-result["times_s"][snapshot_index-1]
                info["source_W"] = {k:v/dt for k,v in result["intervals"][snapshot_index-1]["source_J"].items()}
        if "times_s" in result and snapshot_index!=0:
            index = -1 if snapshot_index is None else snapshot_index-1
            info.update(time_s=result["times_s"][index+1 if index>=0 else -1],
                        power_scale=result["power_scale"][index])
    encoded = json.dumps(info, ensure_ascii=False, allow_nan=False).encode("utf-8")
    stream = StringIO()

    def emit(header, values, fmt="%.17g"):
        stream.write(header + "\n")
        np.savetxt(stream, values, fmt=fmt)

    def scalar(name, values, count):
        emit(f"SCALARS {name} double 1\nLOOKUP_TABLE default", _array(values, (count,), name))

    stream.write("# vtk DataFile Version 3.0\n")
    stream.write(f"OS Physics SI display_scale={display_scale:.17g}\n")
    stream.write("ASCII\nDATASET UNSTRUCTURED_GRID\n")
    emit(f"FIELD FieldData 1\nmetadata_utf8 1 {len(encoded)} unsigned_char",
         np.frombuffer(encoded, dtype=np.uint8), "%d")
    emit(f"POINTS {n} double", geometry)
    width = cells.shape[1]
    emit(f"CELLS {m} {(width+1)*m}", cells, str(width) + " %d"*width)
    emit(f"CELL_TYPES {m}", np.full(m, 24 if order == 2 else 10), "%d")
    stream.write(f"POINT_DATA {n}\n")
    emit("VECTORS reference_m double", nodes)
    emit("VECTORS displacement_m double", u)
    emit("VECTORS deformed_m double", deformed)
    emit("VECTORS reaction_N double", reaction)
    for name in ("cartesian_reaction_N","stop_nodal_N","foundation_nodal_N"):
        if name in solid:
            vectors = solid[name]+solid.get("mid_"+name,[])
            emit(f"VECTORS {name} double", _array(vectors,(n,3),name))
    if kind == "assembly":
        scalar("temperature_K", thermal_field(result["temperature_K"], "temperature_K"), n)
        power = np.asarray(result["projection"]["nodal_power_W"]) * info.get("power_scale", 1.)
        if snapshot_index is None and "applied_power_W" in result:
            power = result["applied_power_W"]
        elif snapshot_index:
            for extra in result.get("additional_projections",{}).values():
                power += np.asarray(extra["nodal_power_W"])*extra["power_scale"][snapshot_index-1]
        if snapshot_index!=0:
            scalar("nodal_power_W", thermal_field(power, "nodal_power_W", integrated=True), n)
    elif mesh.get("delta_K") is not None:
        scalar("delta_K", thermal_field(mesh["delta_K"], "delta_K"), n)
    stream.write(f"CELL_DATA {m}\n")
    emit("TENSORS stress_Pa double", tensor)
    scalar("material_id", mesh["material_ids"], m)
    if labels is not None:
        names = {name:i for i,name in enumerate(info["metadata"]["part_names"])}
        scalar("part_id",[names[label] for label in labels],m)
    if "elastic_energy" in solid:
        scalar("elastic_energy_J",solid["elastic_energy"]["cell_J"],m)
    if kind == "assembly":
        emit("VECTORS flux_W_m2 double", _array(result["flux_W_m2"], (m, 3), "flux_W_m2"))
    with Path(path).open("x", encoding="ascii") as destination:
        destination.write(stream.getvalue())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--display-scale", type=float, default=0.0)
    parser.add_argument("--snapshot-index",type=int)
    args = parser.parse_args()
    try:
        case = loads(args.case.read_text(encoding="utf-8"))
        if not isinstance(case, dict):
            raise ValueError("expected JSON object")
        write_vtk(args.output, case, display_scale=args.display_scale,snapshot_index=args.snapshot_index)
    except (OSError, TypeError, ValueError, KeyError, RuntimeError, ArithmeticError, IndexError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
