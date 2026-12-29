"""Legacy ASCII VTK export of solid and assembly tetrahedra."""

import argparse
from io import StringIO
import json
from pathlib import Path

import numpy as np

from . import solve


def _array(values, shape, name):
    a = np.asarray(values, dtype=float)
    if a.shape != shape or not np.isfinite(a).all():
        raise ValueError(f"{name} needs finite data with shape {shape}")
    return a


def write_vtk(path, case, result=None, *, display_scale=0.0):
    """Write a new VTK file, solving case if no corresponding result is supplied."""
    kind = case.get("kind")
    if kind not in ("solid", "assembly"):
        raise ValueError("export requires a solid or assembly case")
    if not np.isfinite(display_scale) or display_scale < 0:
        raise ValueError("display_scale must be finite and nonnegative")
    if result is None:
        result = solve(case)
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
    stress = _array(solid["stress_Pa"], (m, 6), "stress_Pa")
    tensor = stress[:, [0, 3, 5, 3, 1, 4, 5, 4, 2]].reshape(-1, 3)
    geometry = _array(nodes + display_scale * u, (n, 3), "display geometry")
    info = dict(kind=kind, frame=mesh["frame"], display_scale=float(display_scale),
                metadata=case.get("metadata", {}))
    if kind == "assembly":
        info.update(source=case["absorption"]["source"], reference_K=case["reference_K"])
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
    emit(f"CELLS {m} {5*m}", cells, "4 %d %d %d %d")
    emit(f"CELL_TYPES {m}", np.full(m, 10), "%d")
    stream.write(f"POINT_DATA {n}\n")
    emit("VECTORS reference_m double", nodes)
    emit("VECTORS displacement_m double", u)
    emit("VECTORS deformed_m double", deformed)
    if kind == "assembly":
        scalar("temperature_K", result["temperature_K"], n)
        scalar("nodal_power_W", result["projection"]["nodal_power_W"], n)
    elif mesh.get("delta_K") is not None:
        scalar("delta_K", mesh["delta_K"], n)
    stream.write(f"CELL_DATA {m}\n")
    emit("TENSORS stress_Pa double", tensor)
    scalar("material_id", mesh["material_ids"], m)
    if kind == "assembly":
        emit("VECTORS flux_W_m2 double", _array(result["flux_W_m2"], (m, 3), "flux_W_m2"))
    with Path(path).open("x", encoding="ascii") as destination:
        destination.write(stream.getvalue())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--display-scale", type=float, default=0.0)
    args = parser.parse_args()
    try:
        case = json.loads(args.case.read_text(encoding="utf-8"))
        if not isinstance(case, dict):
            raise ValueError("expected JSON object")
        write_vtk(args.output, case, display_scale=args.display_scale)
    except (OSError, TypeError, ValueError, KeyError, RuntimeError, ArithmeticError, IndexError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
