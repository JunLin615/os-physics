"""Compare captured tetrahedral fields on separate meshes using temporary disk tables."""
import argparse
from contextlib import ExitStack, closing
from fractions import Fraction
from itertools import combinations
import json
import sqlite3
from time import perf_counter

import numpy as np

from . import frontier_store as store
from ._material_stress import _bary
from .study import _Grid, _edited
from .voxel import _integrate


def _rows(db,data,key,saved,index,field,block):
    meta,signature = store._field_meta(db,data,key,saved,index,field)
    chunk = meta["chunk"]
    for offset in range(0,meta["total"],chunk):
        rows = json.loads(store._checked_chunk(db,index,field,offset,signature))
        if len(rows) != min(chunk,meta["total"]-offset):
            raise ValueError("wrong field chunk length")
        for start in range(0,len(rows),block):
            yield from rows[start:start+block]


def _index(db):
    # RTree bounds are float32. Use the scan if outward rounding failed
    # (e.g. subnormals), and always filter again with original doubles.
    if db.execute("SELECT sqlite_compileoption_used('ENABLE_RTREE')").fetchone()[0]:
        db.execute("CREATE VIRTUAL TABLE boxes USING rtree(i,x0,x1,y0,y1,z0,z1)")
        db.execute("INSERT INTO boxes SELECT i,x0,x1,y0,y1,z0,z1 FROM tet")
        if not db.execute("""SELECT 1 FROM boxes b JOIN tet t USING(i)
            WHERE b.x0>t.x0 OR b.y0>t.y0 OR b.z0>t.z0
               OR b.x1<t.x1 OR b.y1<t.y1 OR b.z1<t.z1 LIMIT 1""").fetchone():
            return
        db.execute("DROP TABLE boxes")
    db.execute("CREATE VIEW boxes AS SELECT i,x0,x1,y0,y1,z0,z1 FROM tet")


def _ids(row,n):
    if len(row) != n or any(type(i) is not int or i < 0 for i in row) or len(set(row)) != n:
        raise ValueError("invalid mesh indices")
    return row


def _build(db, nodes, cells, values, location, edges=(), mids=()):
    db.executescript("""
        PRAGMA cache_size=-2048;
        PRAGMA temp_store=FILE;
        CREATE TABLE vertex (i INTEGER PRIMARY KEY,x,y,z,v,used DEFAULT 0, UNIQUE(x,y,z));
        CREATE TABLE edge (i INTEGER PRIMARY KEY,a,b,v,used DEFAULT 0, UNIQUE(a,b));
        CREATE TABLE tet (i INTEGER PRIMARY KEY,x0,x1,y0,y1,z0,z1,xyz,v,volume);
    """)
    width = None

    def vector(value):
        nonlocal width
        v = np.asarray(value)
        if v.ndim > 1 or not v.size or v.dtype.kind not in "fiu" or not np.isfinite(v).all():
            raise ValueError("expected finite scalars or vectors")
        if width is not None and v.size != width:
            raise ValueError("inconsistent field components")
        width = v.size
        return v.astype(float).reshape(-1).tolist()

    nodal = location != "cells"
    vertices = zip(nodes,values,strict=True) if nodal else ((p,None) for p in nodes)
    for i,(point,value) in enumerate(vertices):
        p = np.asarray(point)
        if p.shape != (3,) or p.dtype.kind not in "fiu" or not np.isfinite(p).all():
            raise ValueError("expected finite xyz")
        db.execute("INSERT INTO vertex(i,x,y,z,v) VALUES(?,?,?,?,?)",
                   (i,*p.astype(float).tolist(),json.dumps(vector(value)) if nodal else None))
    for i,(edge,value) in enumerate(zip(edges,mids,strict=True)):
        a,b = sorted(_ids(edge,2))
        db.execute("INSERT INTO edge(i,a,b,v) VALUES(?,?,?,?)",(i,a,b,json.dumps(vector(value))))
    elements = ((t,None) for t in cells) if nodal else zip(cells,values,strict=True)
    for i,(tet,value) in enumerate(elements):
        xyz, local = [], []
        for j in _ids(tet,4):
            row = db.execute("SELECT x,y,z,v FROM vertex WHERE i=?",(j,)).fetchone()
            if row is None:
                raise ValueError("unknown vertex")
            db.execute("UPDATE vertex SET used=1 WHERE i=?",(j,))
            xyz.append(row[:3])
            if nodal:
                local.append(json.loads(row[3]))
        if location == "p2":
            for pair in combinations(tet,2):
                keys = sorted(pair)
                row = db.execute("SELECT v FROM edge WHERE a=? AND b=?",keys).fetchone()
                if row is None:
                    raise ValueError("missing quadratic edge value")
                db.execute("UPDATE edge SET used=1 WHERE a=? AND b=?",keys)
                local.append(json.loads(row[0]))
        x = np.asarray(xyz)
        dv = abs(float(np.linalg.det(x[1:]-x[0])))/6
        if not np.isfinite(dv) or dv <= 0:
            raise ValueError("degenerate tetrahedron")
        bounds = np.stack((x.min(0),x.max(0)),axis=1).ravel().tolist()
        db.execute("INSERT INTO tet VALUES(?,?,?,?,?,?,?,?,?,?)",
                   (i,*bounds,json.dumps(xyz),json.dumps(local if nodal else vector(value)),dv))
    if (not db.execute("SELECT 1 FROM tet LIMIT 1").fetchone() or
            db.execute("SELECT 1 FROM vertex WHERE used=0 LIMIT 1").fetchone() or
            db.execute("SELECT 1 FROM edge WHERE used=0 LIMIT 1").fetchone()):
        raise ValueError("empty mesh or unused field entries")
    _index(db)
    db.commit()
    return width


def _points(db):
    for i,x,y,z,v in db.execute("SELECT i,x,y,z,v FROM vertex ORDER BY i"):
        yield i,(x,y,z),np.asarray(json.loads(v))
    # Form the exact midpoint of represented endpoints, including boundary edges.
    for i,x,y,z,u,v,w,value in db.execute("""
        SELECT e.i,a.x,a.y,a.z,b.x,b.y,b.z,e.v FROM edge e
        JOIN vertex a ON a.i=e.a JOIN vertex b ON b.i=e.b ORDER BY e.i"""):
        yield ["edge",i],tuple((Fraction(a)+Fraction(b))/2 for a,b in ((x,u),(y,v),(z,w))),np.asarray(json.loads(value))


def _candidates(db,lo,hi):
    params = tuple(float(s) for pair in zip(hi,lo) for s in pair)
    return db.execute("""SELECT t.i,t.xyz,t.v FROM boxes b CROSS JOIN tet t
        WHERE b.x0<=? AND b.x1>=? AND b.y0<=? AND b.y1>=? AND b.z0<=? AND b.z1>=?
          AND t.i=b.i AND t.x0<=? AND t.x1>=? AND t.y0<=? AND t.y1>=?
          AND t.z0<=? AND t.z1>=? ORDER BY t.i""",params*2)


def _sample(source,target,limit):
    missing, peak = [], None
    mapped = skipped = 0
    mean = 0.
    for i,p,observed in _points(target):
        for j,coords,values in _candidates(source,p,p):
            w = _bary(json.loads(coords),p)
            if min(w) < 0:
                continue
            local = json.loads(values)
            if len(local) == 10:
                w = [a*(2*a-1) for a in w]+[4*a*b for a,b in combinations(w,2)]
            predicted = np.asarray(w,float) @ local
            delta = observed-predicted
            norm = float(np.linalg.norm(delta))
            if not np.isfinite(norm):
                raise ValueError("unresolved field difference")
            mapped += 1
            mean += (norm-mean)/mapped
            if peak is None or norm > peak["norm"]:
                peak = dict(norm=norm,node=i,point_m=list(map(float,p)),cell=j,
                            interpolated=predicted.tolist(),target=observed.tolist(),
                            target_minus_interpolated=delta.tolist())
            break
        else:
            skipped += 1
            if len(missing)<limit:
                missing.append(i)
    return dict(mapped=mapped,unmapped=missing,unmapped_count=skipped,peak=peak,
                mean_norm=mean if mapped else None)


def _volume(source,target,compare_cells):
    total = common = error = 0.
    peak = worst = None
    for i,raw,value,dv in target.execute("SELECT i,xyz,v,volume FROM tet ORDER BY i"):
        xyz = np.asarray(json.loads(raw))
        lo,hi = xyz.min(0),xyz.max(0)
        span = hi-lo
        center = lo+span/2

        def planes(x):
            return np.linalg.inv(np.column_stack(((x-center)/span,np.ones(4)))).T

        face = planes(xyz)
        covered = 0.
        for j,other,v in _candidates(source,lo,hi):
            x = np.asarray(json.loads(other))
            if np.any(x.max(0)<=lo) or np.any(x.min(0)>=hi):
                continue
            volume,_ = _integrate([face,planes(x)])
            weight = float(volume*np.prod(span))
            if not weight:
                continue
            covered += weight
            if compare_cells:
                delta = np.asarray(json.loads(value))-json.loads(v)
                norm = float(np.linalg.norm(delta))
                error += norm*weight
                if peak is None or norm > peak["norm"]:
                    peak = dict(norm=norm,target_cell=i,source_cell=j,
                                target_minus_source=delta.tolist(),overlap_m3=weight)
        total += dv
        common += covered
        fraction = (dv-covered)/dv
        if worst is None or abs(fraction) > abs(worst["fraction"]):
            worst = dict(cell=i,fraction=fraction)
    if not np.isfinite([total,common,error]).all():
        raise ValueError("unresolved overlap integral")
    result = dict(target_m3=total,overlap_m3=common,target_minus_overlap_m3=total-common,
                  worst_relative_deficit=worst)
    if compare_cells:
        result.update(peak=peak,mean_norm=error/common if common else None)
    return result


def compare(left, right, *, indices, field, unit, frame, location="nodes",
            nodes="result/case/structure/nodes_m", cells="result/case/structure/tetrahedra",
            edges="result/fields/structure/mid_edges", mids="result/fields/structure/mid_displacement_m",
            volume=False, block=1024, missing_limit=1024, mesh_paths=None):
    """Compare mesh peers, or opt into independent studies with named mesh edits."""
    started = perf_counter()
    if mesh_paths is not None and (not isinstance(mesh_paths,(list,tuple)) or
            any(not isinstance(p,str) or not p or p.split("/")[0] in {"frame","kind","source"}
                for p in mesh_paths)):
        raise ValueError("name individual discretization paths")
    if (len(indices)!=2 or not all(isinstance(v,str) and v.strip() for v in (field,unit,frame))
            or location not in ("nodes","p2","cells") or type(block) is not int or block<1
            or type(missing_limit) is not int or missing_limit<0):
        raise ValueError("provide two indices, field, unit, frame, location and valid page limits")
    meshes, records = [], []
    identity = peer = width = None
    with ExitStack() as stack:
        for path,index in zip((left,right),indices):
            db = stack.enter_context(store._open(path))
            db.execute("BEGIN")
            data,key,_ = store._header(db)
            first,last = data.get("shard",[0,data["total"]])
            if type(index) is not int or not first <= index < last:
                raise ValueError("index outside journal")
            saved = next(store._rows(db,key,index-first,index-first+1))
            grid = _Grid(**data["job"])
            point = grid.point(index)
            case = grid.inputs(point)
            if case.get("frame",frame) != frame:
                raise ValueError("expected the common frame")
            if saved["index"] != index or any(saved[k]!=v for k,v in point.items()):
                raise ValueError("selection differs from archived record")
            if mesh_paths is None:
                if len(grid.meshes)<2:
                    raise ValueError("study requires mesh peers")
                current = store._dump([data["source"],data["job"]])
                if records and (identity != current or point["select"][:2]+point["select"][3:] != peer
                                or point["select"][2] == records[0]["select"][2]):
                    raise ValueError("select distinct mesh peers of the same study")
                peer = point["select"][:2]+point["select"][3:]
            else:
                masked = _edited(case,dict.fromkeys(mesh_paths))
                current = store._dump([data["source"],grid.analysis,masked])
                if records and current != identity:
                    raise ValueError("source, analysis or resolved inputs outside mesh_paths differ")
            identity = current
            records.append(dict(index=index,revision=data["revision"],select=point["select"],
                                environment=data.get("environment"),journal_sha256=key,
                                inputs_sha256=store._digest(store._dump(case))))
            mesh = stack.enter_context(closing(sqlite3.connect("")))
            def read(name):
                return _rows(db,data,key,saved,index,name,block)
            extra = (read(edges),read(mids)) if location=="p2" else ()
            components = _build(mesh,read(nodes),read(cells),read(field),location,*extra)
            if width is not None and width!=components:
                raise ValueError("field component counts differ")
            width = components
            records[-1].update(
                spatial_index=mesh.execute("SELECT type FROM sqlite_master WHERE name='boxes'").fetchone()[0]=="table",
                temporary_bytes=mesh.execute("PRAGMA page_size").fetchone()[0] *
                                mesh.execute("PRAGMA page_count").fetchone()[0])
            meshes.append(mesh)

        def direction(a,b):
            if location=="cells":
                return _volume(a,b,True)
            result = _sample(a,b,missing_limit)
            if volume:
                result["volume"] = _volume(a,b,False)
            return result

        return dict(source=data["source"],frame=frame,unit=unit,field=field,records=records,
                    location=location,on_right=direction(*meshes),on_left=direction(*meshes[::-1]),
                    mesh_paths=mesh_paths,elapsed_s=perf_counter()-started)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("left")
    parser.add_argument("right")
    parser.add_argument("--indices",nargs=2,type=int,required=True)
    for k in ("field","unit","frame","nodes","cells","edges","mids","location"):
        parser.add_argument("--"+k,required=k not in ("nodes","cells","edges","mids","location"),default=argparse.SUPPRESS)
    parser.add_argument("--mesh-path",action="append",dest="mesh_paths")
    parser.add_argument("--volume",action="store_true")
    parser.add_argument("--block",type=int,default=1024)
    parser.add_argument("--missing-limit",type=int,default=1024)
    try:
        print(json.dumps(compare(**vars(parser.parse_args())),allow_nan=False))
    except (ValueError,IndexError,KeyError,TypeError,OSError,sqlite3.Error) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
