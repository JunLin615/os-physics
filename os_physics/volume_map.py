"""Blockwise intersections of two stored, disjoint tetrahedral meshes."""
from tempfile import TemporaryDirectory
from pathlib import Path

import numpy as np

from . import field_store as store


def _tiles(x, t, size):
    for i in range(0, len(t), size):
        ids = t[i:i+size]
        if ids.min() < 0 or ids.max() >= len(x):
            raise ValueError(f"invalid connectivity near cell {i}")
        points = x[ids].astype(float)
        dv = np.abs(np.linalg.det(points[:, 1:]-points[:, :1]))/6
        if not np.isfinite(dv).all() or dv.min() <= 0:
            raise ValueError(f"degenerate volume near cell {i}")
        yield i, ids, points, dv


def _mesh(folder, nodes, cells):
    specs = store.catalog(folder)["fields"]
    x, t = store.array(folder, nodes), store.array(folder, cells)
    if (specs[nodes]["unit"] != "m" or x.shape[1:] != (3,)
            or specs[cells]["unit"] != "index" or t.dtype.kind != "i"
            or t.shape[1:] != (4,)):
        raise ValueError("give stored xyz in m and tetrahedral indices")
    return x, t


def transfer(source, target, directory, *, field, location, provenance, revision,
             nodes="x", cells="t", block_rows=4096, coverage_rtol=1e-8, nodal_steps=None, nonnegative=False):
    """Map P0 or P1 values onto stored cells and optionally P1 nodes with a two-level spatial index."""
    if nodal_steps is not None and (type(nodal_steps) is not int or nodal_steps < 0):
        raise ValueError("give nonnegative integer nodal_steps")
    if (type(nonnegative) is not bool and nonnegative != "moments") or (nonnegative and nodal_steps is None):
        raise ValueError("nonnegative requires a nodal projection")
    a, b = store.catalog(source), store.catalog(target)
    if a["frame"] != b["frame"]:
        raise ValueError("use a common frame")
    if type(block_rows) is not int or block_rows < 1 or not 0 <= coverage_rtol < 1:
        raise ValueError("give positive block_rows and coverage_rtol in [0,1)")
    sx, st = _mesh(source, nodes, cells)
    tx, tt = _mesh(target, nodes, cells)
    values = store.array(source, field)
    if location not in ("cells", "nodes") or len(values) != len(st if location == "cells" else sx):
        raise ValueError("align the field with source cells or nodes")
    data = values.reshape(len(values), -1)
    total = np.zeros(data.shape[1])
    sent = np.zeros_like(total)
    bounds = []
    for i, ids, points, dv in _tiles(sx, st, block_rows):
        bounds.append((points.min(axis=(0,1)), points.max(axis=(0,1))))
        means = data[ids].mean(axis=1) if location == "nodes" else data[i:i+len(ids)]
        if nonnegative and np.any((data[ids] if location == "nodes" else means) < 0):
            raise ValueError("nonnegative projection requires nonnegative source values")
        if not np.isfinite(means).all():
            raise ValueError(f"invalid source values near cell {i}")
        total += dv @ means
    boxes = np.asarray(bounds)
    find = store._box_index(boxes[:, 0], boxes[:, 1])
    trailing = values.shape[1:]
    specs = dict(x=dict(path=nodes, unit="m", dtype="float64", shape=tx.shape),
                 t=dict(path=cells, unit="index", dtype="int64", shape=tt.shape),
                 mean=dict(path=field, unit=a["fields"][field]["unit"],
                           dtype="float64", shape=(len(tt), *trailing)))
    audit = dict(incomplete_source_count=0, source_blocks=len(bounds), block_pairs=0)

    def chunks():
        for i, x in store.blocks(target, nodes, block_rows=block_rows):
            yield "x", i, x
        for i, dst, right, dv in _tiles(tx, tt, block_rows):
            if rhs is not None:
                np.add.at(lump, dst, dv[:, None]/4)
            mapped = np.zeros((len(dst), data.shape[1]))
            received = np.zeros(len(dst))
            for k in find(right.min(axis=(0,1)), right.max(axis=(0,1))):
                audit["block_pairs"] += 1
                part = slice(k*block_rows, (k+1)*block_rows)
                src = st[part]
                left = sx[src].astype(float)
                candidates = store._box_index(left.min(axis=1), left.max(axis=1))
                local = data if location == "nodes" else data[part]
                load, volume = store._integrals(src, left, local, location, candidates,
                                                covered[part], dst, right, rhs)
                mapped += load
                received += volume
            bad = np.flatnonzero(abs(received/dv-1) > coverage_rtol)
            if bad.size:
                raise ValueError(f"require full coverage at target cell {i+bad[0]}")
            sent[:] += mapped.sum(axis=0)
            yield "t", i, dst
            yield "mean", i, (mapped/dv[:, None]).reshape(len(dst), *trailing)
        for i, ids, _, dv in _tiles(sx, st, block_rows):
            fraction = covered[i:i+len(ids)]/dv
            if fraction.max() > 1+coverage_rtol:
                raise ValueError("excess coverage across target blocks")
            audit["incomplete_source_count"] += int(np.count_nonzero(abs(fraction-1) > coverage_rtol))

        if rhs is not None:
            yield from _project(tx, tt, block_rows, rhs, lump, trailing, nodal_steps, scratch, audit,
                                sent if nonnegative else None, nonnegative == "moments")

    rhs = None
    with TemporaryDirectory() as scratch:
        covered = np.memmap(Path(scratch)/"coverage", mode="w+", dtype=float, shape=len(st))
        if nodal_steps is not None:
            specs["nodal"] = dict(specs["mean"], shape=(len(tx), *trailing))
            rhs = np.memmap(Path(scratch)/"rhs", mode="w+", dtype=float, shape=(len(tx), data.shape[1]))
            lump = np.memmap(Path(scratch)/"lump", mode="w+", dtype=float, shape=len(tx))
        manifest = store.write_blocks(directory, specs, chunks(), frame=a["frame"],
                                      source=provenance, revision=revision)
        del covered, rhs
        if nodal_steps is not None:
            del lump
    return dict(manifest=manifest, source=a["source"], source_revision=a["revision"],
                target=b["source"], target_revision=b["revision"], location=location,
                source_integral=total.reshape(trailing).tolist(),
                overlap_integral=sent.reshape(trailing).tolist(), **audit)


def _moment_projector(x, t, size, rhs, lump, scratch, totals, trailing, audit):
    """Dual semismooth Newton projection in the row-sum norm."""
    rows = np.memmap(Path(scratch)/"moments", mode="w+", dtype=float, shape=(len(x),4))
    origin = x.min(axis=0)
    scale = x.max(axis=0)-origin
    target = np.zeros((4,len(totals)))
    target[0] = totals
    # The centroid of N_i is (M x)_i / lump_i, not the vertex itself.
    for _, ids, points, dv in _tiles(x, t, size):
        z = (points-origin)/scale
        np.add.at(rows[:,1:], ids, (z+z.sum(axis=1,keepdims=True))*dv[:,None,None]/20)
    chunks = range(0,len(x),size)
    for i in chunks:
        s = slice(i,i+size)
        rows[s,0] = 1
        rows[s,1:] /= lump[s,None]
        target[1:] += ((x[s]-origin)/scale).T @ rhs[s]

    def physical(moments):
        return (origin[:,None]*moments[0]+scale[:,None]*moments[1:]).reshape(3,*trailing).tolist()

    audit["overlap_first_moment"] = physical(target)

    def project(u):
        actual = np.zeros_like(target)
        for j, total in enumerate(totals):
            if total == 0:
                u[:,j] = 0
                continue

            def evaluate(dual):
                residual = -target[:,j].copy()
                hessian = np.zeros((4,4))
                objective = dual @ target[:,j]
                for i in chunks:
                    s = slice(i,i+size)
                    basis = rows[s]
                    v = np.maximum(u[s,j]-basis @ dual, 0.)
                    weight = lump[s]*v
                    residual += basis.T @ weight
                    hessian += basis.T @ ((lump[s]*(v>0))[:,None]*basis)
                    objective += .5*(weight @ v)
                return objective, residual, hessian

            dual = np.zeros(4)
            for _ in range(60):
                value, residual, hessian = evaluate(dual)
                if np.max(abs(residual)) <= 1e-11*total:
                    break
                direction = np.linalg.lstsq(hessian,residual,rcond=None)[0]
                if np.linalg.norm(hessian @ direction-residual) > .1*np.linalg.norm(residual):
                    direction = residual/lump.sum()
                for _ in range(32):
                    trial, error, _ = evaluate(dual+direction)
                    if (trial <= value-1e-4*(residual @ direction)
                            or np.max(abs(error)) <= 1e-11*total):
                        break
                    direction *= .5
                else:
                    raise ValueError("unresolved moment projection line search")
                dual += direction
            else:
                raise ValueError("infeasible or unresolved nonnegative moments")
            for i in chunks:
                s = slice(i,i+size)
                u[s,j] = np.maximum(u[s,j]-rows[s] @ dual, 0.)
            actual[:,j] = target[:,j]+residual
        audit["projected_first_moment"] = physical(actual)

    return project


def _project(x, t, size, rhs, lump, trailing, steps, scratch, audit, totals, moments):
    """Row-sum lumping, then optional matrix-free Richardson sweeps."""
    u = np.memmap(Path(scratch)/"solution", mode="w+", dtype=float, shape=rhs.shape)
    starts = range(0, len(x), size)
    for i in starts:
        s = slice(i, i+size)
        if lump[s].min() <= 0:
            raise ValueError("nodal projection requires all target nodes used")
        u[s] = rhs[s]/lump[s, None]
    enforce = _moment_projector(x,t,size,rhs,lump,scratch,totals,trailing,audit) if moments else None

    def project():
        if enforce is not None:
            return enforce(u)
        # Project onto the nonnegative simplex in the lumped norm.
        # Removing entries below the common shift can only raise it.
        if np.any(totals < 0):
            raise ValueError("negative overlap total")
        shift = np.full(len(totals), -np.inf)
        previous = None
        while True:
            amount = np.zeros_like(totals)
            volume = np.zeros_like(totals)
            count = np.zeros(len(totals), dtype=int)
            for i in starts:
                s = slice(i, i+size)
                active = u[s] > shift
                amount += lump[s] @ np.where(active, u[s], 0.)
                volume += lump[s] @ active
                count += active.sum(axis=0)
            if np.array_equal(previous, count):
                break
            if np.any((volume == 0) & (totals > 0)):
                raise ValueError("unresolved positive mass")
            shift = np.divide(amount-totals, volume, out=np.zeros_like(totals), where=volume>0)
            shift[totals == 0] = np.inf
            previous = count
        for i in starts:
            s = slice(i, i+size)
            u[s] = np.maximum(u[s]-shift, 0.)

    if totals is not None:
        project()
        audit["nonnegative"] = True
    # Each element's consistent mass relative to its lumped diagonal has
    # eigenvalues 1 and 1/5. Relaxation 5/3 bounds the error factor by 2/3
    # in the lumped norm on any valid mesh.
    audit.update(nodal_steps=steps, last_max_change=None)
    if steps:
        product = np.memmap(Path(scratch)/"product", mode="w+", dtype=float, shape=u.shape)
    for _ in range(steps):
        product.fill(0.)
        for _, ids, _, dv in _tiles(x, t, size):
            local = u[ids]
            np.add.at(product, ids, (local+local.sum(axis=1, keepdims=True))*dv[:, None, None]/20)
        change = np.zeros(u.shape[1])
        for i in starts:
            s = slice(i, i+size)
            delta = (5/3)*(rhs[s]-product[s])/lump[s, None]
            product[s] = u[s]
            u[s] += delta
        if totals is not None:
            project()
        for i in starts:
            s = slice(i, i+size)
            change = np.maximum(change, abs(u[s]-product[s]).max(axis=0))
        audit["last_max_change"] = change.reshape(trailing).tolist()
    total = np.zeros(u.shape[1])
    for i in starts:
        s = slice(i, i+size)
        total += lump[s] @ u[s]
        yield "nodal", i, u[s].reshape(len(u[s]), *trailing)
    audit["projected_integral"] = total.reshape(trailing).tolist()


def spatial_sort(source, directory, *, cell_fields, node_fields, provenance, revision,
                 nodes="x", cells="t", block_rows=4096):
    """Write a Morton-ordered copy with original node indices and a cell back-map."""
    import sqlite3
    from contextlib import closing

    if type(block_rows) is not int or block_rows < 1:
        raise ValueError("positive block_rows required")
    info = store.catalog(source)
    x, t = _mesh(source, nodes, cells)
    by_cell = [cells, *cell_fields]
    by_node = [nodes, *node_fields]
    names = by_cell+by_node
    if len(set(names)) != len(names) or "original_cell" in names:
        raise ValueError("declare each field once and reserve original_cell")
    specs = {}
    arrays = {}
    for name in names:
        arrays[name] = store.array(source, name)
        if len(arrays[name]) != len(t if name in by_cell else x):
            raise ValueError("field length disagrees with declared location")
        specs[name] = {k:v for k,v in info["fields"][name].items() if k != "file"}
    specs["original_cell"] = dict(path="original_cell", unit="index", dtype="int64", shape=[len(t)])
    lo = x.min(axis=0).astype(float)
    span = x.max(axis=0)-lo
    if not np.isfinite(span).all() or min(span) <= 0:
        raise ValueError("require a finite three-dimensional mesh")

    def chunks(db):
        # A disk B-tree limits the in-memory sort to the current block.
        db.execute("CREATE TABLE ordering (code INTEGER, id INTEGER, PRIMARY KEY(code,id)) WITHOUT ROWID")
        for start, _, points, _ in _tiles(x,t,block_rows):
            coords = np.clip((points.mean(axis=1)-lo)/span, 0., 1.)
            grid = (coords*((1<<21)-1)).astype(np.int64)
            keys = np.zeros(len(grid), dtype=np.int64)
            for bit in range(21):
                for axis in range(3):
                    keys |= ((grid[:,axis] >> bit) & 1) << (3*bit+axis)
            db.executemany("INSERT INTO ordering VALUES (?,?)",
                           ((int(k), start+j) for j,k in enumerate(keys)))
        for name in by_node:
            for start in range(0,len(x),block_rows):
                yield name, start, arrays[name][start:start+block_rows]
        ordered = db.execute("SELECT id FROM ordering ORDER BY code,id")
        for start in range(0,len(t),block_rows):
            ids = np.array(ordered.fetchmany(block_rows)).ravel()
            yield "original_cell", start, ids
            for name in by_cell:
                yield name, start, arrays[name][ids]

    with TemporaryDirectory() as work, closing(sqlite3.connect(str(Path(work)/"keys"))) as db:
        return store.write_blocks(directory, specs, chunks(db), frame=info["frame"],
                                  source=provenance, revision=revision)
