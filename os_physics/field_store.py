"""Local, row-addressable numeric field exchange for trusted results."""
import argparse
import json
from pathlib import Path

import numpy as np

from . import project, study


_FORMAT = "os-physics/fields-1"


def _put(out, chunk, name, start):
    chunk = np.asarray(chunk)
    if (type(start) is not int or start < 0 or chunk.ndim != out.ndim
            or not len(chunk) or start+len(chunk) > len(out)
            or chunk.shape[1:] != out.shape[1:] or chunk.dtype.kind not in "fiu"
            or not np.isfinite(chunk).all()
            or (out.dtype.kind == "i" and (chunk.dtype.kind == "f" or
                (chunk.dtype.kind == "u" and np.any(chunk > np.iinfo(np.int64).max))))):
        raise ValueError(f"invalid numeric rows for {name} at {start}")
    with np.errstate(over="raise"):
        out[start:start+len(chunk)] = chunk
    return start+len(chunk)


def write_blocks(directory, fields, chunks, *, frame, source, revision):
    """Consume one pass of interleaved (field, start, rows) from a solver."""
    if not all(isinstance(v, str) and v.strip() for v in (frame, source, revision)):
        raise ValueError("name the coordinate frame, source and revision")
    if not isinstance(fields, dict) or not fields:
        raise ValueError("give named fields")
    root = Path(directory)
    root.mkdir()
    manifest = dict(format=_FORMAT, frame=frame, source=source, revision=revision, fields={})
    arrays = {}
    for i, (name, spec) in enumerate(fields.items()):
        if (not isinstance(spec, dict) or set(spec) != {"path", "unit", "dtype", "shape"}
                or not all(isinstance(s, str) and s.strip() for s in (name, spec["path"], spec["unit"]))
                or spec["dtype"] not in ("float64", "int64")
                or not isinstance(spec["shape"], (list, tuple)) or not spec["shape"]
                or any(type(d) is not int or d < 1 for d in spec["shape"])):
            raise ValueError("give path, unit, float64 or int64 dtype and positive shape per field")
        filename = f"field-{i}.npy"
        arrays[name] = np.lib.format.open_memmap(root/filename, mode="w+", dtype=spec["dtype"],
                                                 shape=tuple(spec["shape"]))
        manifest["fields"][name] = dict(spec, shape=list(spec["shape"]), file=filename)
    cursor = dict.fromkeys(fields, 0)
    for name, start, rows in chunks:
        if name not in arrays or start != cursor[name]:
            raise ValueError(f"expected contiguous rows for a declared field, got {name} at {start}")
        cursor[name] = _put(arrays[name], rows, name, start)
    for name, array in arrays.items():
        if cursor[name] != len(array):
            raise ValueError(f"incomplete {name} at row {cursor[name]}")
        array.flush()
    with (root/"manifest.json").open("x", encoding="utf8") as stream:
        json.dump(manifest, stream, allow_nan=False)
    return manifest


def write(directory, result, fields, *, frame, source, revision, block_rows=65536):
    """Export named rectangular arrays without a second full in-memory copy."""
    if not all(isinstance(v, str) and v.strip() for v in (frame, source, revision)):
        raise ValueError("name the coordinate frame, source and revision")
    if type(block_rows) is not int or block_rows < 1 or not isinstance(fields, dict) or not fields:
        raise ValueError("give named fields and a positive integer block_rows")
    root = Path(directory)
    root.mkdir()
    manifest = dict(format=_FORMAT, frame=frame, source=source, revision=revision, fields={})
    for i, (name, spec) in enumerate(fields.items()):
        if (not isinstance(name, str) or not name.strip() or set(spec) != {"path", "unit", "dtype"}
                or spec["dtype"] not in ("float64", "int64")
                or not all(isinstance(s, str) and s.strip() for s in spec.values())):
            raise ValueError("give path, unit and float64 or int64 dtype per field")
        data = study.read(result, spec["path"])
        if not isinstance(data, (list, np.ndarray)) or not len(data):
            raise ValueError(f"{name} needs nonempty rows")
        filename = f"field-{i}.npy"
        for start in range(0, len(data), block_rows):
            chunk = np.asarray(data[start:start+block_rows])
            if start == 0:
                shape = (len(data), *chunk.shape[1:])
                out = np.lib.format.open_memmap(root/filename, mode="w+", dtype=spec["dtype"], shape=shape)
            _put(out, chunk, name, start)
        out.flush()
        del out
        manifest["fields"][name] = dict(**spec, shape=list(shape), file=filename)
    with (root/"manifest.json").open("x", encoding="utf8") as stream:
        json.dump(manifest, stream, allow_nan=False)
    return manifest


def catalog(directory):
    info = project.loads((Path(directory)/"manifest.json").read_text(encoding="utf8"))
    if info["format"] != _FORMAT:
        raise ValueError("unsupported field format")
    return info


def array(directory, name):
    """Return a read-only memory map, safe to slice before converting to lists."""
    root = Path(directory)
    fields = catalog(root)["fields"]
    spec = fields[name]
    file = spec["file"]
    if file not in {f"field-{i}.npy" for i in range(len(fields))} or (root/file).is_symlink():
        raise ValueError("invalid field file")
    data = np.load(root/file, mmap_mode="r", allow_pickle=False)
    if (spec["dtype"] not in ("float64", "int64") or data.dtype != spec["dtype"]
            or list(data.shape) != spec["shape"]):
        raise ValueError("field differs from manifest")
    return data


def blocks(directory, name, *, start=0, stop=None, block_rows=65536):
    """Yield (first row, read-only array) for a half-open range of a local field."""
    data = array(directory, name)
    end = len(data) if stop is None else stop
    if (any(type(v) is not int for v in (start, end, block_rows))
            or not 0 <= start < end <= len(data) or block_rows < 1):
        raise ValueError("choose a nonempty field range and positive block_rows")
    for i in range(start, end, block_rows):
        yield i, data[i:min(i+block_rows, end)]


def integrate_volume(directory, nodes, cells, field, location, *, start=0, stop=None, block_rows=65536):
    """Integrate scalar or array-valued P0/P1 data on a range of stored tetrahedra."""
    info = catalog(directory)
    specs = info["fields"]
    xyz, tetra, data = (array(directory, name) for name in (nodes, cells, field))
    if (specs[nodes]["unit"] != "m" or xyz.shape[1:] != (3,)
            or specs[cells]["unit"] != "index" or tetra.dtype.kind != "i"
            or tetra.shape[1:] != (4,) or location not in ("nodes", "cells")
            or len(data) != (len(xyz) if location == "nodes" else len(tetra))):
        raise ValueError("give xyz in m, four integer indices and aligned nodes or cells field")
    volume = 0.
    total = np.zeros(data.shape[1:])
    first = np.zeros((3, *data.shape[1:]))
    for offset, ids in blocks(directory, cells, start=start, stop=stop, block_rows=block_rows):
        if ids.min() < 0 or ids.max() >= len(xyz):
            raise ValueError(f"invalid connectivity near cell {offset}")
        x = xyz[ids].astype(float)
        values = data[ids] if location == "nodes" else data[offset:offset+len(ids)]
        if not np.isfinite(x).all() or not np.isfinite(values).all():
            raise ValueError(f"nonfinite volume data near cell {offset}")
        dv = np.abs(np.linalg.det(x[:, 1:]-x[:, :1]))/6
        if not np.isfinite(dv).all() or min(dv) <= 0:
            raise ValueError(f"degenerate cell near {offset}")
        volume += float(dv.sum())
        if location == "nodes":
            mean = values.mean(axis=1)
            # Integral of barycentric products is V*(1+delta_ij)/20.
            weights = dv[:, None, None]*(x+x.sum(axis=1, keepdims=True))/20
            first += np.tensordot(weights, values, axes=([0,1],[0,1]))
        else:
            mean = values
            first += (np.tensordot(dv[:, None]*x.mean(axis=1), values, axes=(0,0)))
        total += np.tensordot(dv, mean, axes=(0,0))
    return dict(frame=info["frame"], source=info["source"], revision=info["revision"],
                nodes=nodes, cells=cells, field=field, location=location, unit=specs[field]["unit"],
                start=start, stop=len(tetra) if stop is None else stop, volume_m3=volume,
                integral=total.tolist(), first_moment=first.tolist())


def compare(left, right, *, block_rows=65536):
    """Exact, index-aligned comparison of named arrays in two field exports."""
    if type(block_rows) is not int or block_rows < 1:
        raise ValueError("give positive block_rows")
    a, b = catalog(left), catalog(right)
    report = {}
    for name in sorted(a["fields"].keys() | b["fields"].keys()):
        x, y = a["fields"].get(name), b["fields"].get(name)
        if x is None or y is None:
            report[name] = dict(equal=False, missing="left" if x is None else "right")
            continue
        changes = [k for k in ("path", "unit", "dtype", "shape") if x[k] != y[k]]
        if a["frame"] != b["frame"]:
            changes.append("frame")
        if changes:
            report[name] = dict(equal=False, incompatible=changes, left=x, right=y)
            continue
        other = array(right, name)
        count, first, largest = 0, None, None
        integer = x["dtype"] == "int64"
        for offset, data in blocks(left, name, block_rows=block_rows):
            target = other[offset:offset+len(data)]
            if not np.isfinite(data).all() or not np.isfinite(target).all():
                raise ValueError(f"nonfinite field {name} near row {offset}")
            ids = np.flatnonzero(data != target)
            if not len(ids):
                continue
            count += len(ids)

            def sample(flat):
                idx = [int(i) for i in np.unravel_index(flat, data.shape)]
                idx[0] += offset
                return dict(index=idx, left=data.flat[flat].item(), right=target.flat[flat].item())

            if first is None:
                first = sample(ids[0])
            # Python ints avoid overflow on signed connectivity differences.
            with np.errstate(over="ignore"):
                delta = abs(data.ravel()[ids].astype(object if integer else float)-target.ravel()[ids])
            j = int(np.argmax(delta))
            if largest is None or delta[j] > largest["absolute"]:
                largest = dict(sample(ids[j]), absolute=int(delta[j]) if integer else float(delta[j]))
        if largest and not integer and not np.isfinite(largest["absolute"]):
            largest.update(absolute=None, overflow=True)
        report[name] = dict(equal=count == 0, changed=count, first=first, largest=largest)
    def origin(info):
        return {k: info[k] for k in ("source", "revision", "frame")}
    return dict(fields_equal=all(row["equal"] for row in report.values()), fields=report,
                left=origin(a), right=origin(b))


def register(left, right):
    """Verify a pure reindexing of P1 tetrahedra, returning right indices in left order."""
    def keys(mesh):
        points = mesh["nodes_m"]
        if not points or any(len(p) != 3 or any(type(x) not in (float, int)
                             or not np.isfinite(float(x)) for x in p) for p in points):
            raise ValueError("give finite xyz vertices")
        labels = mesh.get("node_ids")
        if labels is not None and (len(labels) != len(points)
                                   or any(type(k) is not str or not k for k in labels)
                                   or len(set(labels)) != len(labels)):
            raise ValueError("give unique node_ids")
        nodes = [(tuple(p), labels[i] if labels is not None else None)
                 for i, p in enumerate(points)]
        if len(set(nodes)) != len(nodes):
            raise ValueError("ambiguous coincident nodes require node_ids")
        cells = []
        for tet in mesh["tetrahedra"]:
            if (len(tet) != 4 or any(type(i) is not int or not 0 <= i < len(nodes) for i in tet)
                    or len(set(tet)) != 4):
                raise ValueError("expected four distinct vertex indices")
            cells.append(frozenset(nodes[i] for i in tet))
        if not cells or len(set(cells)) != len(cells):
            raise ValueError("give distinct tetrahedra")
        return nodes, cells

    if left["frame"] != right["frame"]:
        raise ValueError("different mesh frames")
    result = {}
    for key, a, b in zip(("nodes", "cells"), keys(left), keys(right)):
        lookup = {entry: i for i, entry in enumerate(b)}
        if set(a) != set(b):
            raise ValueError(f"unmatched {key}")
        result[key] = [lookup[entry] for entry in a]
    return result


def compare_registered(left, right, *, location, limit=8):
    """Compare one JSON field after verifying its reference geometry and topology."""
    if location not in ("nodes", "cells"):
        raise ValueError("choose nodes or cells")
    if left["unit"] != right["unit"] or left["name"] != right["name"]:
        raise ValueError("different field names or units")
    mapping = register(left["mesh"], right["mesh"])
    order = mapping[location]
    if any(len(obj["values"]) != len(order) for obj in (left, right)):
        raise ValueError("one value per entity required")
    report = compare_json(left["values"], [right["values"][i] for i in order], limit=limit)
    return dict(report, right_indices=mapping, location=location, name=left["name"], unit=left["unit"])


def _box_index(lo, hi):
    """Median-split bounding volume tree, with deterministic source ordering."""
    centers = (lo+hi)/2

    def build(ids):
        lower, upper = lo[ids].min(axis=0), hi[ids].max(axis=0)
        if len(ids) <= 16:
            return lower, upper, ids, ()
        axis = np.ptp(centers[ids], axis=0).argmax()
        mid = len(ids)//2
        order = ids[np.argpartition(centers[ids, axis], mid)]
        return lower, upper, None, (build(order[:mid]), build(order[mid:]))

    root = build(np.arange(len(lo)))

    def query(low, high):
        stack, found = [root], []
        while stack:
            lower, upper, ids, children = stack.pop()
            if np.any(upper <= low) or np.any(lower >= high):
                continue
            if children:
                stack.extend(children)
            else:
                found.extend(ids[((hi[ids] > low) & (lo[ids] < high)).all(axis=1)])
        return sorted(found)
    return query


def _positive_projection(mass, rhs, nodes, moments):
    """Minimize P1 squared error with componentwise conservation on a small mesh."""
    from scipy.optimize import linprog, minimize

    xyz = np.asarray(nodes, float)
    tests = np.ones((1, len(xyz)))
    if moments:
        tests = np.vstack((tests, ((xyz-xyz.mean(axis=0))/np.ptp(xyz, axis=0)).T))
    volume = mass.sum()
    operator = mass/volume
    constraints = tests @ operator
    solution = np.zeros_like(rhs)
    for j, load in enumerate(rhs.T):
        total = load.sum()
        if total == 0:
            continue
        if total < 0:
            raise ValueError("negative integrated source")
        target = load/total
        goal = tests @ target
        start = linprog(np.zeros(len(xyz)), A_eq=constraints, b_eq=goal, bounds=(0, None))
        if start.status == 2:
            raise ValueError("infeasible nonnegative conservation on target mesh")
        if not start.success:
            raise RuntimeError("unresolved nonnegative feasibility")

        def objective(x):
            y = operator @ x
            return (.5*y-target) @ x, y-target

        fit = minimize(objective, start.x, jac=True, method="SLSQP",
                       constraints=dict(type="eq", fun=lambda x: constraints @ x-goal,
                                        jac=lambda x: constraints),
                       bounds=[(0, None)]*len(xyz), options=dict(ftol=1e-13, maxiter=500))
        if (not fit.success or not np.isfinite(fit.x).all() or min(fit.x) < 0
                or max(abs(constraints @ fit.x-goal)) > 1e-9):
            raise RuntimeError("unresolved nonnegative projection: "+fit.message)
        solution[:, j] = fit.x*(total/volume)
    return solution


def _integrals(src, left, data, location, candidates, covered, dst, right, rhs=None):
    from .voxel import _integrate
    nodal = rhs is not None
    mapped = np.zeros((len(dst), data.shape[1]))
    received = np.zeros(len(dst))
    for j, tet in enumerate(right):
        low, high = tet.min(axis=0), tet.max(axis=0)
        center, span = (low+high)/2, high-low

        def planes(points):
            return np.linalg.inv(np.column_stack(((points-center)/span, np.ones(4)))).T

        face = planes(tet)
        for i in candidates(low, high):
            basis = planes(left[i])
            if nodal and location == "nodes":
                v, moment, gram = _integrate([face, basis], quadratic=True)
            else:
                v, moment = _integrate([face, basis])
            if not v:
                continue
            weight = v*np.prod(span)
            covered[i] += weight
            received[j] += weight
            if nodal:
                if location == "nodes":
                    load = face @ gram @ basis.T @ data[src[i]]
                else:
                    load = np.outer(face @ np.r_[moment, v], data[i])
                rhs[dst[j]] += np.prod(span)*load
            if location == "nodes":
                mapped[j] += np.prod(span)*(np.r_[moment, v] @ basis.T @ data[src[i]])
            else:
                mapped[j] += weight*data[i]

    return mapped, received


def transfer_to_store(source, target, directory, *, nodes, cells, location, provenance,
                      revision, block_rows=65536, coverage_rtol=1e-8):
    """Transfer an in-memory source to stored target cells in bounded target blocks."""
    from ._remap import _cells
    info = catalog(target)
    mesh = source["mesh"]
    if not mesh["frame"] or mesh["frame"] != info["frame"]:
        raise ValueError("use a common mesh frame")
    if location not in ("nodes", "cells") or not 0 <= coverage_rtol < 1:
        raise ValueError("use nodes or cells and coverage_rtol in [0,1)")
    register(mesh, mesh)
    src, left, dv = _cells(mesh)
    if np.any(dv <= 0):
        raise ValueError("degenerate source tetrahedron")
    xyz, tetra = array(target, nodes), array(target, cells)
    if (info["fields"][nodes]["unit"] != "m" or xyz.shape[1:] != (3,)
            or info["fields"][cells]["unit"] != "index" or tetra.dtype.kind != "i"
            or tetra.shape[1:] != (4,)):
        raise ValueError("give stored xyz in m and tetrahedral indices")
    values = np.asarray(source["values"])
    count = len(src) if location == "cells" else len(mesh["nodes_m"])
    if (values.dtype.kind not in "iuf" or not values.size or values.ndim < 1
            or len(values) != count or not np.isfinite(values).all()):
        raise ValueError("one finite scalar or array per source entity")
    data = values.astype(float).reshape(count, -1)
    candidates = _box_index(left.min(axis=1), left.max(axis=1))
    covered = np.zeros(len(src))
    sent = np.zeros(data.shape[1])
    shape = (len(tetra), *values.shape[1:])
    fields = dict(x=dict(path=nodes, unit="m", dtype="float64", shape=xyz.shape),
                  t=dict(path=cells, unit="index", dtype="int64", shape=tetra.shape),
                  mean=dict(path=source["name"], unit=source["unit"], dtype="float64", shape=shape))

    def generate():
        for i, x in blocks(target, nodes, block_rows=block_rows):
            yield "x", i, x
        for i, dst in blocks(target, cells, block_rows=block_rows):
            if dst.min() < 0 or dst.max() >= len(xyz):
                raise ValueError(f"invalid connectivity near cell {i}")
            right = xyz[dst].astype(float)
            volume = np.abs(np.linalg.det(right[:, 1:]-right[:, :1]))/6
            if not np.isfinite(volume).all() or min(volume) <= 0:
                raise ValueError(f"degenerate target tetrahedron near cell {i}")
            mapped, received = _integrals(src, left, data, location, candidates, covered, dst, right)
            bad = np.flatnonzero(abs(received/volume-1) > coverage_rtol)
            if bad.size:
                raise ValueError(f"require full coverage at target cell {i+bad[0]}")
            sent[:] += mapped.sum(axis=0)
            yield "t", i, dst
            yield "mean", i, (mapped/volume[:, None]).reshape(len(dst), *shape[1:])
        if max(covered/dv) > 1+coverage_rtol:
            raise ValueError("excess coverage across target blocks")

    manifest = write_blocks(directory, fields, generate(), frame=mesh["frame"],
                            source=provenance, revision=revision)
    means = data if location == "cells" else data[src].mean(axis=1)
    return dict(manifest=manifest, target_source=info["source"], target_revision=info["revision"],
                source_integral=(dv @ means).reshape(shape[1:]).tolist(),
                overlap_integral=sent.reshape(shape[1:]).tolist(),
                incomplete_source=np.flatnonzero(abs(covered/dv-1) > coverage_rtol).tolist())


def transfer_cells(source, target, *, location, coverage_rtol=1e-8, nodal=False, nonnegative=None):
    """Integrate source P0/P1 fields over arbitrary straight target tetrahedra."""
    from ._remap import _cells

    mesh = source["mesh"]
    if not mesh["frame"] or mesh["frame"] != target["frame"]:
        raise ValueError("use a common mesh frame")
    if location not in ("nodes", "cells") or not 0 <= coverage_rtol < 1:
        raise ValueError("use nodes or cells and coverage_rtol in [0,1)")
    for obj in (mesh, target):
        register(obj, obj)
    src, left, dv = _cells(mesh)
    dst, right, volume = _cells(target)
    if min(dv.min(), volume.min()) <= 0:
        raise ValueError("degenerate tetrahedron")
    values = np.asarray(source["values"])
    count = len(src) if location == "cells" else len(mesh["nodes_m"])
    if (values.dtype.kind not in "iuf" or not values.size or len(values.shape) < 1
            or len(values) != count or not np.isfinite(values).all()):
        raise ValueError("one finite scalar or array per source entity")
    if nonnegative is not None and (not nodal or nonnegative not in ("total", "moments")
                                    or np.any(values < 0)):
        raise ValueError("use nonnegative sources and total or moments with nodal projection")
    data = values.astype(float).reshape(count, -1)
    means = data if location == "cells" else data[src].mean(axis=1)
    lo, hi = left.min(axis=1), left.max(axis=1)
    candidates = _box_index(lo, hi)
    if nodal:
        rhs = np.zeros((len(target["nodes_m"]), data.shape[1]))
    covered = np.zeros(len(src))
    mapped, received = _integrals(src, left, data, location, candidates, covered,
                                  dst, right, rhs if nodal else None)
    outgoing, incoming = covered/dv, received/volume
    if max(outgoing.max(), incoming.max()) > 1+coverage_rtol:
        raise ValueError("excess coverage, check overlapping cells or geometry scale")
    missing = np.flatnonzero(abs(incoming-1) > coverage_rtol).tolist()
    unused = np.flatnonzero(abs(outgoing-1) > coverage_rtol).tolist()

    def restore(row):
        return row.reshape(values.shape[1:]).tolist()

    # Keep partial integrals for auditing, never invent values for holes.
    averages = [restore(row/v) if abs(f-1) <= coverage_rtol else None
                for row, v, f in zip(mapped, volume, incoming)]
    total, sent = dv @ means, mapped.sum(axis=0)
    details = {}
    if nodal:
        from scipy.sparse import coo_matrix
        from scipy.sparse.linalg import splu

        if missing or len(np.unique(dst)) != len(rhs):
            raise ValueError("nodal projection requires complete target coverage and used nodes")
        blocks = volume[:, None, None]*(1+np.eye(4))/20
        rows, cols = np.broadcast_arrays(dst[:, :, None], dst[:, None, :])
        mass = coo_matrix((blocks.ravel(), (rows.ravel(), cols.ravel())),
                          shape=(len(rhs), len(rhs))).tocsc()
        if nonnegative is None:
            solution = splu(mass).solve(rhs)
        else:
            nodes = np.asarray(target["nodes_m"], float)
            solution = _positive_projection(mass, rhs, nodes, nonnegative == "moments")
            details.update(nonnegative=nonnegative,
                           overlap_first_moment=list(map(restore, nodes.T @ rhs)),
                           projected_first_moment=list(map(restore, nodes.T @ (mass @ solution))))
        averages = list(map(restore, solution))
        details.update(nodal_integrals=list(map(restore, rhs)),
                       projected_integral=restore((mass @ solution).sum(axis=0)))
    return dict(mesh=target, name=source["name"], unit=source["unit"], **details,
                location="nodes" if nodal else "cells",
                values=averages, source_fraction=outgoing.tolist(), target_fraction=incoming.tolist(),
                incomplete_target=missing, incomplete_source=unused,
                source_integral=restore(total), overlap_integral=restore(sent),
                unmapped_integral=restore(total-sent), overlap_by_cell=list(map(restore, mapped)))


def compare_json(left, right, *, limit=8):
    """Locate exact differences in two decoded JSON trees with typed path components."""
    import math
    if type(limit) is not int or limit < 1:
        raise ValueError("give positive integer limit")
    groups = {key: dict(count=0, examples=[]) for key in
              ("missing", "type", "discrete", "integer", "float")}

    def record(category, path, **detail):
        group = groups[category]
        group["count"] += 1
        if len(group["examples"]) < limit:
            group["examples"].append(dict(path=path, **detail))

    def visit(a, b, path):
        if type(a) is not type(b):
            record("type", path, left=type(a).__name__, right=type(b).__name__)
        elif isinstance(a, dict):
            for k in sorted(a.keys() | b.keys()):
                if k in a and k in b:
                    visit(a[k], b[k], path+[k])
                else:
                    record("missing", path+[k], side="right" if k in a else "left")
        elif isinstance(a, list):
            for i, (x, y) in enumerate(zip(a, b)):
                visit(x, y, path+[i])
            for i in range(min(len(a), len(b)), max(len(a), len(b))):
                record("missing", path+[i], side="right" if i < len(a) else "left")
        elif a != b:
            if type(a) in (int, float):
                category = "integer" if type(a) is int else "float"
                absolute = abs(a-b)
                overflow = category == "float" and not math.isfinite(absolute)
                group = groups[category]
                prior = group.get("largest")
                if prior is None or (not prior["overflow"] and absolute > prior["absolute"]):
                    group["largest"] = dict(path=path, left=a, right=b, overflow=overflow,
                                            absolute=None if overflow else absolute)
            else:
                category = "discrete"
            record(category, path, left=a, right=b)

    for obj in (left, right):
        json.dumps(obj, allow_nan=False)
    visit(left, right, [])
    return dict(equal=not any(g["count"] for g in groups.values()), groups=groups)


def _digest(path):
    import hashlib
    with path.open("rb") as stream:
        digest = hashlib.sha256()
        for part in iter(lambda: stream.read(1024*1024), b""):
            digest.update(part)
        return digest.hexdigest()


def _json(path, data):
    with path.open("x", encoding="utf8") as stream:
        json.dump(data, stream, allow_nan=False)


def _read_step(path, case_hash):
    hashes = project.loads((path/"checks.json").read_text(encoding="utf8"))
    if hashes["case"] != case_hash or hashes["step"] != path.name:
        raise ValueError("step does not belong to this case or clock")
    actual = {p.name: _digest(p) for p in path.iterdir() if p.name != "checks.json"}
    if actual != hashes["files"]:
        raise ValueError(f"field checksum mismatch in {path.name}")
    return project.loads((path/"row.json").read_text(encoding="utf8"))


class Journal:
    """Single-writer dynamic field series for JSON-compatible solver states."""

    def __init__(self, directory, fields, *, frame, source, revision, case, resume=False, _trusted_steps=0):
        if not all(isinstance(v, str) and v.strip() for v in (frame, source, revision)):
            raise ValueError("name frame, source and revision")
        self.root = Path(directory)
        record = self.root/"case.json"
        self.origin = dict(frame=frame, source=source, revision=revision)
        spec = project.loads(json.dumps(dict(format="os-physics/journal-1", fields=fields,
                                             case=case, **self.origin), allow_nan=False))
        self.fields = spec["fields"]
        if resume:
            if project.loads(record.read_text(encoding="utf8")) != spec:
                raise ValueError("journal case, fields or provenance changed")
        else:
            self.root.mkdir()
            _json(record, spec)
        self.key = _digest(record)
        self.count = 0
        self.time_s = None
        self.intent = self.root/"bench-next.json" if (
            isinstance(case,dict) and case.get("analysis")=="bench_stream") else None
        if _trusted_steps and self.intent and self.intent.exists():
            # The writer announces the next directory before publishing it.
            # An interrupted rename can leave the announced last step absent.
            record = project.loads(self.intent.read_text(encoding="utf8"))
            index = record["index"]
            if (type(index) is not int or index < _trusted_steps-1
                    or record["case"] != self.key):
                raise ValueError("invalid bench journal append index")
            stop = index + int(self._path(index).exists())
            if self._path(index+1).exists():
                raise ValueError("stale bench journal append index")
            self.count = _trusted_steps-1
            paths = (self._path(i) for i in range(self.count,stop))
        else:
            paths = sorted(self.root.glob("step-*"))
        for path in paths:
            if path != self._path(self.count):
                raise ValueError("missing step in journal")
            if self.count+1 < _trusted_steps:
                self.count += 1
                continue
            row = _read_step(path, self.key)
            self.time_s = self._clock(row)
            self.count += 1

        if self.count < _trusted_steps:
            raise ValueError("journal ends before checkpoint")

    def _path(self, index):
        return self.root/f"step-{index:09d}"

    def _clock(self, row):
        end = row.get("time_s")
        if (not isinstance(end, (int,float)) or isinstance(end, bool) or not np.isfinite(end)
                or self.time_s is not None and end <= self.time_s):
            raise ValueError("give strictly increasing finite time_s")
        return end

    def read(self, index):
        if type(index) is not int or not 0 <= index < self.count:
            raise IndexError("select a committed journal step")
        return _read_step(self._path(index), self.key)

    def append(self, row):
        from tempfile import TemporaryDirectory

        end = self._clock(row)
        target = self._path(self.count)
        with TemporaryDirectory(dir=self.root) as work:
            stage = Path(work)/"stage"
            write(stage, row, self.fields, **self.origin)
            _json(stage/"row.json", row)
            hashes = {p.name: _digest(p) for p in stage.iterdir()}
            _json(stage/"checks.json", dict(case=self.key, step=target.name, files=hashes))
            if self.intent:
                intent = Path(work)/"next"
                _json(intent,dict(case=self.key,index=self.count))
                intent.replace(self.intent)
            stage.rename(target)
        self.time_s = end
        self.count += 1
        return target


def stream(directory, case, *, source, revision, stop=None, resume=False, replay_from=None,
           analysis=None):
    """Commit transient surface contact after each accepted step, or replay a range.

    stop excludes the indexed step. With replay_from, verify through stop
    without rewriting fields. Trusted local files, one writer per directory.
    """
    from tempfile import TemporaryDirectory
    from .surface_contact import _advance

    root = Path(directory)
    if analysis == "import_contact":
        from .import_contact import compile_case
        case = compile_case(**case)
    elif analysis is not None:
        raise ValueError("stream accepts only import_contact or a direct case")
    case = project.loads(json.dumps(case, allow_nan=False))
    if (case.get("kind") != "surface_contact" or not (case.get("thermal") or {}).get("times_s")
            or case.get("rail") is not None or case.get("checkpoint") is not None):
        raise ValueError("stream requires transient surface_contact without rail or checkpoint")
    if not all(isinstance(s, str) and s.strip() for s in (source, revision)):
        raise ValueError("name source and revision")
    count = len(case["steps"])
    end = count if stop is None else stop
    if type(end) is not int or not 0 < end <= count:
        raise ValueError("stop must be a positive step count within the case")
    replay = replay_from is not None
    if replay and (resume or type(replay_from) is not int or not 0 <= replay_from < end):
        raise ValueError("use replay_from before stop without resume")
    spec = dict(format="os-physics/contact-stream-1", case=case, revision=revision, source=source)
    record = root/"case.json"
    if resume or replay:
        if project.loads(record.read_text(encoding="utf8")) != spec:
            raise ValueError("case, revision or source changed")
    else:
        root.mkdir()
        _json(record, spec)
    case_hash = _digest(record)
    completed = sorted(p.name for p in root.glob("step-*"))
    def path(i):
        return root/f"step-{i:09d}"
    if completed != [path(i).name for i in range(len(completed))]:
        raise ValueError("missing step in stream")
    start = replay_from if replay else len(completed)
    if (replay and end > len(completed)) or start > end:
        raise ValueError("requested range inconsistent with completed steps")
    restart = _read_step(path(start-1), case_hash) if start else None
    fields = dict(temperature=dict(path="temperature_K", unit="K", dtype="float64"),
                  displacement=dict(path="structure/displacement_m", unit="m", dtype="float64"),
                  pressure=dict(path="pressure_Pa", unit="Pa", dtype="float64"))
    if case["structure"].get("order") == 2:
        fields.update(mid_temperature=dict(path="mid_temperature_K", unit="K", dtype="float64"),
                      mid_displacement=dict(path="structure/mid_displacement_m", unit="m", dtype="float64"))

    def accept(i, row):
        if replay:
            if row != _read_step(path(i), case_hash):
                raise ValueError(f"replay differs at step {i}")
            return
        with TemporaryDirectory(dir=root) as work:
            stage = Path(work)/"stage"
            write(stage, row, fields, frame=case["structure"]["frame"],
                  source=source, revision=revision)
            _json(stage/"row.json", row)
            hashes = {p.name: _digest(p) for p in stage.iterdir()}
            _json(stage/"checks.json", dict(case=case_hash, step=path(i).name, files=hashes))
            stage.rename(path(i))

    args = {k: v for k, v in case.items() if k not in ("kind", "metadata")}
    out = _advance(**args, start=start, stop=end, restart=restart, accept=accept)
    out.pop("history")
    return dict(start=start, stop=end, replay=replay, geometry=out)


def observe(directory, *, start=0, stop=None, observations=None):
    """Fit named faces from selected committed displacement and temperature maps."""
    from ._tag_pose import observe as fit

    root = Path(directory)
    record = root/"case.json"
    case_hash = _digest(record)
    spec = project.loads(record.read_text(encoding="utf8"))
    case = spec["case"]
    metadata = case.get("metadata", {})
    if spec["format"] != "os-physics/contact-stream-1" or "bodies" not in metadata:
        raise ValueError("expected an imported contact stream")
    if observations is None:
        observations = metadata.get("observations")
    surfaces = {(body, group): np.asarray(tris)+report["node_offset"]
                for body, report in metadata["bodies"].items()
                for group, tris in report["faces"].items()}
    model = case["structure"]
    xyz = np.asarray(model["nodes_m"])
    times = case["thermal"]["times_s"]
    end = sum(1 for _ in root.glob("step-*")) if stop is None else stop
    if type(start) is not int or type(end) is not int or not 0 <= start < end < len(times):
        raise ValueError("choose a nonempty interval of committed steps")
    output = {}
    for i in range(start, end):
        path = root/f"step-{i:09d}"
        if not path.is_dir():
            raise ValueError(f"step {i} not committed")
        hashes = project.loads((path/"checks.json").read_text(encoding="utf8"))
        if hashes["case"] != case_hash or hashes["step"] != path.name:
            raise ValueError("step does not belong to this case or clock")
        def check(name):
            if _digest(path/name) != hashes["files"][name]:
                raise ValueError(f"field checksum mismatch in {path.name}")
        check("manifest.json")
        fields = catalog(path)["fields"]
        for name in ("temperature", "displacement"):
            check(fields[name]["file"])
        row = dict(time_s=float(times[i+1]), temperature_K=array(path, "temperature"),
                   structure=dict(displacement_m=array(path, "displacement")))
        result = fit(xyz, surfaces, dict(frame=model["frame"], history=[row]), observations)
        for name, obs in result.items():
            sample = obs["history"].pop()
            sample["index"] = i
            output.setdefault(name, obs)["history"].append(sample)
    return output


def audit(directory, *, start=0, stop=None):
    """Check an accepted interval from endpoint enthalpy and external powers."""
    from .surface_contact import _interfaces

    root = Path(directory)
    record = root/"case.json"
    file_hash = _digest(record)
    spec = project.loads(record.read_text(encoding="utf8"))
    if spec["format"] != "os-physics/contact-stream-1":
        raise ValueError("expected a thermal contact stream")
    case = spec["case"]
    model, thermal = case["structure"], case["thermal"]
    times = thermal["times_s"]
    completed = len(list(root.glob("step-*")))
    end = completed if stop is None else stop
    if type(start) is not int or type(end) is not int or not 0 <= start < end <= completed:
        raise ValueError("choose a nonempty accepted interval")
    x = np.asarray(model["nodes_m"])
    cells = np.asarray(model["tetrahedra"])
    ids = model["material_ids"]
    volume = np.abs(np.linalg.det(x[cells[:, 1:]]-x[cells[:, :1]]))/6
    capacity = np.asarray(thermal["capacity_J_m3K"])[ids]
    slope = ref = 0.
    if thermal.get("capacity_law") is not None:
        law = thermal["capacity_law"]
        slope = np.asarray(law["slope_J_m3K2"])[ids, None]
        ref = np.asarray(law["reference_K"])[ids, None]
    patches = case["patches"]
    quadratic = model.get("order") == 2
    if quadratic:
        from ._quadratic_contact import audit_mesh
        index, edge_ids, baseline = audit_mesh(x, cells, patches, model["frame"], thermal, volume)
    else:
        index = _interfaces(x, model["tetrahedra"], patches, True, model["frame"])[0]
        baseline = sum(thermal["nodal_power_W"])
    rigid = np.array([p.get("other") is None for p in patches])
    contact = np.zeros(len(patches))
    cavity = [np.zeros(len(c["faces"])) for c in thermal.get("cavities", [])]
    pairs = {}
    for i, spec in enumerate(thermal.get("cavities", [])):
        if "group_sizes" in spec:
            ports = spec.get("surroundings_K")
            count = len(spec["group_sizes"])+(0 if ports is None else np.atleast_1d(ports).shape[-1])
            pairs[str(i)] = np.zeros((count, count))
    links = {key: np.zeros(len(case.get(key, []))) for key in ("ties", "joints")}

    def row(i):
        return _read_step(root/f"step-{i:09d}", file_hash)

    initial = np.asarray(row(start-1)["temperature_K"] if start else thermal["initial_K"])
    source = deposited = outside = work = fixed = baths = stored = 0.
    coolant = thermal.get("coolant_streams", [])
    out = np.zeros(len(coolant))
    fluid_source = np.zeros(len(coolant))
    for i in range(start, end):
        step = row(i)
        dt = times[i+1]-times[i]
        source += dt*(baseline + sum(case["steps"][i].get("extra_power_W", [])))
        for stop_report in step.get("solid_stops", {}).values():
            source += dt*sum(stop_report["absorbed_W"])
        deposited += dt*sum(step.get("friction_nodal_W", []))
        outside += dt*step.get("friction_external_W", 0.)
        work += sum(step["slip_work_J"])
        fixed += dt*sum(step.get("sink_W", []))
        baths += dt*sum(step.get("bath_out_W", []))
        contact += dt*np.bincount(index, weights=step["heat_out_W"], minlength=len(patches))
        for wall, watts in zip(cavity, step.get("cavity_out_W", []), strict=True):
            wall += dt*np.asarray(watts)
        for key, matrix in pairs.items():
            matrix += dt*np.asarray(step["cavity_pairs_W"][key])
        for j, report in enumerate(step.get("coolant_streams", [])):
            out[j] += dt*report["heat_out_W"]
            for seg in coolant[j]["segments"]:
                watts = seg.get("source_W", 0.)
                fluid_source[j] += dt*(watts[i] if isinstance(watts, list) else watts)
        stored += step["stored_J"]
        for key, values in links.items():
            for j, link in enumerate(step["structure"].get(key, [])):
                values[j] += dt*link.get("heat_a_to_b_W", 0.)
    final = np.asarray(step["temperature_K"])
    if quadratic:
        initial = np.broadcast_to(initial, final.shape)
        edges, indices = edge_ids
        mid = row(start-1)["mid_temperature_K"] if start else thermal.get("initial_mid_K", initial[edges].mean(axis=1))
        # P2 tetrahedral means weight vertices by -1/20 and edges by 1/5.
        delta = np.asarray(step["mid_temperature_K"])-mid
        avg = delta[indices].sum(axis=1)/5-(final-initial)[cells].sum(axis=1)/20
        change = float(volume @ (capacity*avg))
    else:
        # Integrate the affine vertex law directly over the endpoint change.
        mean_capacity = capacity[:, None] + slope*((initial[cells]+final[cells])/2-ref)
        change = float(volume @ (mean_capacity*(final-initial)[cells]).mean(axis=1))
    tie_change = 0.
    if case.get("ties"):
        from ._axial_ties import Ties
        ties = Ties(x, model["tetrahedra"], case["ties"], True)
        tie_change = float(ties.capacity @ (final-initial))
        if start and ties.cores:
            ties.commit(row(start-1)["tie_cores"])
        for state in step.get("tie_cores", []):
            _, cap, _, previous = ties.cores[state["tie"]]
            tie_change += cap*(state["core_K"]-previous)
        change += tie_change
    external = {str(i): float(cavity[i].sum()) for i, c in enumerate(thermal.get("cavities", []))
                if c.get("surroundings_K") is not None}
    fluid = {}
    rejected = fixed + baths + float(contact[rigid].sum()) + sum(external.values())
    if coolant:
        previous = row(start-1)["coolant_streams"] if start else None
        gains = np.zeros(len(coolant))
        for j, stream in enumerate(coolant):
            for k, seg in enumerate(stream["segments"]):
                if "capacity_J_K" in seg:
                    old = previous[j]["segments"][k]["outlet_K"] if start else seg["initial_K"]
                    new = step["coolant_streams"][j]["segments"][k]["outlet_K"]
                    gains[j] += seg["capacity_J_K"]*(new-old)
        fluid = dict(coolant_storage_J=gains.tolist(), coolant_out_J=out.tolist())
        if fluid_source.any():
            fluid["coolant_source_J"] = fluid_source.tolist()
            source += float(fluid_source.sum())
        change += float(gains.sum())
        rejected += float(out.sum())
    return dict(start=start, stop=end, interval_s=[times[start], times[end]], source_J=source,
                friction_deposited_J=deposited, friction_external_J=outside, slip_work_J=work,
                friction_enabled=case.get("friction_heat_to_faces") is not None,
                fixed_out_J=fixed, bath_out_J=baths, contact_out_J=contact.tolist(),
                rigid=rigid.tolist(), rejected_J=rejected, enthalpy_change_J=change,
                tie_storage_J=tie_change, tie_a_to_b_J=links["ties"].tolist(),
                joint_a_to_b_J=links["joints"].tolist(),
                **(dict(cavity_surroundings_J=external) if external else {}),
                **(dict(cavity_out_J=[v.tolist() for v in cavity]) if cavity else {}),
                **(dict(cavity_pairs_J={k: v.tolist() for k, v in pairs.items()}) if pairs else {}),
                summed_storage_J=stored, imbalance_J=source+deposited-rejected-change, **fluid)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    select = parser.add_mutually_exclusive_group()
    select.add_argument("--create", type=Path, help="JSON case, optional analysis and write options")
    select.add_argument("--field")
    select.add_argument("--compare", type=Path)
    parser.add_argument("--nonnegative", choices=("total", "moments"))
    select.add_argument("--transfer-nodes", type=Path, help="target mesh JSON for P1 projection")
    select.add_argument("--transfer-cells", type=Path, help="target mesh JSON for a source field JSON")
    select.add_argument("--compare-json", type=Path, help="compare two complete JSON files")
    parser.add_argument("--limit", type=int, default=8, help="examples per JSON difference category")
    select.add_argument("--integrate-volume", nargs=4, metavar=("XYZ", "TETS", "FIELD", "LOCATION"))
    select.add_argument("--blocks", help="field name for JSON lines")
    parser.add_argument("--block-rows", type=int, default=65536)
    select.add_argument("--stream", type=Path, help="JSON case, source, revision and stream options")
    select.add_argument("--audit", action="store_true")
    select.add_argument("--observe", action="store_true")
    parser.add_argument("--stop", type=int, help="exclusive row for --blocks or step for --audit or --observe")
    select.add_argument("--resume", action="store_true")
    select.add_argument("--replay-from", type=int)
    parser.add_argument("--start", type=int, default=0)
    parser.add_argument("--count", type=int, default=1)
    args = parser.parse_args()
    if args.nonnegative and not args.transfer_nodes:
        parser.error("--nonnegative requires --transfer-nodes")
    if args.blocks:
        info = catalog(args.directory)
        for i, rows in blocks(args.directory, args.blocks, start=args.start, stop=args.stop,
                              block_rows=args.block_rows):
            print(json.dumps(dict(field=args.blocks, frame=info["frame"], start=i,
                                  spec=info["fields"][args.blocks], rows=rows.tolist()), allow_nan=False))
        return
    if args.integrate_volume:
        output = integrate_volume(args.directory, *args.integrate_volume, start=args.start,
                                  stop=args.stop, block_rows=args.block_rows)
    elif args.transfer_cells or args.transfer_nodes:
        source = project.loads(args.directory.read_text(encoding="utf8"))
        target = project.loads((args.transfer_cells or args.transfer_nodes).read_text(encoding="utf8"))
        output = transfer_cells(source, target, location=source["location"], nodal=bool(args.transfer_nodes),
                                nonnegative=args.nonnegative)
    elif args.compare_json:
        output = compare_json(project.loads(args.directory.read_text(encoding="utf8")),
                              project.loads(args.compare_json.read_text(encoding="utf8")),
                              limit=args.limit)
    elif args.compare:
        output = compare(args.directory, args.compare, block_rows=args.block_rows)
    elif args.observe:
        output = observe(args.directory, start=args.start, stop=args.stop)
    elif args.audit:
        output = audit(args.directory, start=args.start, stop=args.stop)
    elif args.resume or args.replay_from is not None:
        spec = project.loads((args.directory/"case.json").read_text(encoding="utf8"))
        output = stream(args.directory, spec["case"], revision=spec["revision"], source=spec["source"],
                        resume=args.resume, replay_from=args.replay_from)
    elif args.stream:
        spec = project.loads(args.stream.read_text(encoding="utf8"))
        output = stream(args.directory, **spec)
    elif args.create:
        spec = project.loads(args.create.read_text(encoding="utf8"))
        result = project.run(spec.pop("case"), spec.pop("analysis", None))
        output = write(args.directory, result, **spec)
    elif args.field:
        if args.start < 0 or args.count < 1:
            parser.error("use nonnegative start and positive count")
        output = array(args.directory, args.field)[args.start:args.start+args.count].tolist()
    else:
        output = catalog(args.directory)
    print(json.dumps(output, allow_nan=False))


if __name__ == "__main__":
    main()
