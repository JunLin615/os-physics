"""Read two captured mesh peers and compare continuous P1 fields in both directions."""
import argparse
import json
import sqlite3

import numpy as np

from . import frontier_store as store
from ._material_stress import _bary
from .study import _Grid


def _mesh(nodes, cells, values):
    x, t, v = map(np.asarray, (nodes, cells, values))
    if (x.ndim != 2 or x.shape[1] != 3 or t.ndim != 2 or t.shape[1] != 4 or
            not len(t) or t.dtype.kind not in "iu" or t.min() < 0 or t.max() >= len(x) or
            v.ndim not in (1,2) or v.size == 0 or len(v) != len(x) or
            any(a.dtype.kind not in "fiu" or not np.isfinite(a).all() for a in (x,v))):
        raise ValueError("expected finite xyz, tetrahedra and one scalar or vector per node")
    if len(np.unique(t)) != len(x) or len(np.unique(x,axis=0)) != len(x):
        raise ValueError("use connected field nodes without duplicate coordinates")
    x = x.astype(float)
    xyz = x[t]
    if not np.all(np.linalg.det(xyz[:,1:]-xyz[:,:1])):
        raise ValueError("degenerate tetrahedra")
    return x,t,v.astype(float).reshape(len(x),-1)


def _sample(source, target):
    xyz, cells, values = source
    nodes, _, observed = target
    if values.shape[1] != observed.shape[1]:
        raise ValueError("field component counts differ")
    coords = xyz[cells]
    lo, hi = coords.min(axis=1),coords.max(axis=1)
    missing, errors, peak = [], [], None
    for i,p in enumerate(nodes):
        for j in np.flatnonzero(((lo <= p) & (hi >= p)).all(axis=1)):
            w = _bary(coords[j],p)
            if min(w) < 0:
                continue
            predicted = np.asarray(w,float) @ values[cells[j]]
            delta = observed[i]-predicted
            norm = float(np.linalg.norm(delta))
            if not np.isfinite(norm):
                raise ValueError("unresolved field difference")
            errors.append(norm)
            if peak is None or norm > peak["norm"]:
                peak = dict(norm=norm,node=i,point_m=p.tolist(),cell=int(j),
                            interpolated=predicted.tolist(),target=observed[i].tolist(),
                            target_minus_interpolated=delta.tolist())
            break
        else:
            missing.append(i)
    return dict(mapped=len(errors),unmapped=missing,peak=peak,
                mean_norm=float(np.mean(errors)) if errors else None)


def compare(left, right, *, indices, field, unit, frame,
            nodes="result/case/structure/nodes_m", cells="result/case/structure/tetrahedra"):
    """Require the same ordered study and selections differing only by mesh label."""
    if (len(indices)!=2 or not all(isinstance(v,str) and v.strip() for v in (field,unit,frame))):
        raise ValueError("provide two sample indices, a field, unit and common frame")
    meshes, records = [], []
    identity = peer = None
    for path,index in zip((left,right),indices):
        with store._open(path) as db:
            data,_,_ = store._header(db)
        grid = _Grid(**data["job"])
        point = grid.point(index)
        case = grid.inputs(point)
        if case.get("frame",frame) != frame or case.get("order",1) != 1:
            raise ValueError("expected the common frame and linear elements")
        if records and (identity != store._dump([data["source"],data["job"]]) or
                        point["select"][:2]+point["select"][3:] != peer or
                        point["select"][2] == records[0]["select"][2]):
            raise ValueError("select distinct mesh peers of the same study")
        if len(grid.meshes) < 2:
            raise ValueError("study requires mesh peers")
        identity = store._dump([data["source"],data["job"]])
        peer = point["select"][:2]+point["select"][3:]
        records.append(dict(index=index,revision=data["revision"],select=point["select"]))
        meshes.append(_mesh(*(store.slice_field(path,index,k,limit=2**63-1)["rows"]
                              for k in (nodes,cells,field))))
    return dict(source=data["source"],frame=frame,unit=unit,field=field,records=records,
                on_right=_sample(*meshes),on_left=_sample(*meshes[::-1]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("left")
    parser.add_argument("right")
    parser.add_argument("--indices",nargs=2,type=int,required=True)
    for k in ("field","unit","frame","nodes","cells"):
        parser.add_argument("--"+k,required=k not in ("nodes","cells"),default=argparse.SUPPRESS)
    try:
        print(json.dumps(compare(**vars(parser.parse_args())),allow_nan=False))
    except (ValueError,IndexError,KeyError,TypeError,OSError,sqlite3.Error) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
