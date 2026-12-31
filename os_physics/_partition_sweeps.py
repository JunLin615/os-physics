"""Intersection and spatial multiplicity audit of accepted radial gauge paths."""
from math import comb, fsum
from typing import NamedTuple

import numpy as np

from .field_store import _box_index


class _Wedge(NamedTuple):
    group: str | None
    fragment: int
    direction: str
    lo: np.ndarray
    hi: np.ndarray
    normals: np.ndarray
    points: np.ndarray


def wedge(group,fragment,kind,tri,n,patch,m,center):
    """Half spaces of a triangular cone truncated by two ordered planes."""
    rays = patch-center
    old = patch+(((tri[0]-patch) @ n)/(rays @ n))[:,None]*rays
    # Use local edges, avoiding the subtraction of large ray products.
    edges = np.roll(patch,-1,axis=0)-patch
    sides = np.cross(rays,edges)
    if np.cross(edges[0],edges[1]) @ m < 0:
        sides = -sides
    sign = 1 if kind=="retreat_m3" else -1
    normals = np.vstack((sides, -sign*n, sign*m))
    points = np.vstack((patch, old[0], patch[0]))
    vertices = np.vstack((patch,old))
    return _Wedge(group,fragment,kind.removesuffix("_m3"),vertices.min(axis=0),
                  vertices.max(axis=0),normals,points)


def _intersection(*parts):
    from .voxel import _integrate

    # Scale all wedges into one enclosing unit cube. Planes are positive
    # inside. Voxel integration enumerates feasible triple-plane vertices.
    lo = np.min([p.lo for p in parts],axis=0)
    extent = np.max([p.hi for p in parts],axis=0)-lo
    length = max(extent)
    mid = lo+extent/2
    planes = []
    for part in parts:
        normals,points = part.normals,part.points
        if np.any(np.linalg.norm(normals,axis=1)==0):
            raise ValueError("degenerate sweep plane")
        offsets = np.einsum("ij,ij->i",normals,(mid-points)/length)
        planes.append(np.column_stack((normals,offsets)))
    volume,moment = _integrate(planes)
    if volume:
        return float(volume*length**3),(mid+length*moment/volume).tolist()


def audit(parts):
    """Count intersections once per unordered pair, not as a union."""
    hits,unresolved = [],[]
    candidates = 0
    if parts:
        query = _box_index(np.stack([p.lo for p in parts]),np.stack([p.hi for p in parts]))
        for i,a in enumerate(parts):
            for j in query(a.lo,a.hi):
                b = parts[j]
                if j<=i or a.group==b.group:
                    continue  # rays in a validated source group are disjoint
                candidates += 1
                record = dict(groups=[a.group,b.group],fragments=[a.fragment,b.fragment],
                              directions=[a.direction,b.direction])
                try:
                    hit = _intersection(a,b)
                except (ValueError,np.linalg.LinAlgError):
                    unresolved.append(record)
                    continue
                if hit:
                    hits.append(dict(**record,volume_m3=hit[0],centroid_m=hit[1]))
    return dict(candidates=candidates, intersections=hits, unresolved=unresolved,
                pair_sum_m3=fsum(hit["volume_m3"] for hit in hits))


def select(step,gauges):
    """Only retain wedge geometry for gauges explicitly requested together."""
    from .history_compare import _number

    spec = step["sweep_coverage"]
    if not isinstance(spec,dict) or set(spec)-{"gauges","max_order","max_multiple_m3"}:
        raise ValueError("give sweep_coverage gauges and optional max_order, max_multiple_m3")
    names = spec.get("gauges")
    if (not isinstance(names,list) or not names or
            any(not isinstance(k,str) or k not in (gauges or {}) or
                k not in step.get("radial_origins_m",{}) for k in names) or
            len(set(names))!=len(names)):
        raise ValueError("select distinct named radial gauges for sweep_coverage")
    order = spec.get("max_order",3)
    if type(order)!=int or order<2:
        raise ValueError("give integer max_order of at least two")
    if "max_multiple_m3" in spec and _number(spec["max_multiple_m3"])<0:
        raise ValueError("give nonnegative max_multiple_m3")
    return {k:[] for k in names}


def _common(parts,names,order):
    """Visit increasing cliques of overlapping boxes, pruning empty intersections."""
    if not parts:
        return
    query = _box_index(np.stack([p.lo for p in parts]),np.stack([p.hi for p in parts]))

    def visit(indices,remaining):
        last = max(remaining,default=None)
        for j in sorted(remaining):
            ids = (*indices,j)
            pieces = [parts[i] for i in ids]
            record = dict(gauges=[names[i] for i in ids],groups=[p.group for p in pieces],
                          fragments=[p.fragment for p in pieces],
                          directions=[p.direction for p in pieces])
            try:
                hit = _intersection(*pieces)
            except (ValueError,np.linalg.LinAlgError):
                yield dict(**record,reason="intersection")
                return
            if hit:
                if len(ids)>order:
                    yield dict(**record,reason="max_order")
                    return
                yield dict(**record,volume_m3=hit[0],centroid_m=hit[1])
                if j!=last:
                    yield from visit(ids,remaining & later(j))

    def later(i):
        a = parts[i]
        # A group is disjoint internally, but its name is local to a gauge.
        return {j for j in query(a.lo,a.hi)
                if j>i and (names[j]!=names[i] or parts[j].group!=a.group)}

    for i in range(len(parts)):
        yield from visit((i,),later(i))


def coverage(selection,reports,*,gauges,max_order=3,max_multiple_m3=None):
    """Invert subset sums to count each region of constant multiplicity once."""
    parts = [part for name in gauges for part in selection[name]]
    names = [name for name in gauges for _ in selection[name]]
    gross = fsum(row[k] for name in gauges for row in reports[name]["materials"].values()
                 for k in ("advance_m3","retreat_m3") if k in row)
    hits = []
    report = dict(gauges=gauges,max_order=max_order,gross_m3=gross,intersections=hits)
    for row in _common(parts,names,max_order):
        if "reason" in row:
            if max_multiple_m3 is not None:
                raise ValueError("unresolved sweep_coverage, inspect without max_multiple_m3")
            return dict(**report,status="unresolved",failure=row)
        hits.append(row)

    # At multiplicity n, order-k intersections count that volume C(n,k) times.
    depth = max((len(h["gauges"]) for h in hits),default=1)
    exact = {}
    for k in range(depth,0,-1):
        total = gross if k==1 else fsum(h["volume_m3"] for h in hits if len(h["gauges"])==k)
        exact[k] = fsum([total]+[-comb(n,k)*v for n,v in exact.items()])
    if min(exact.values()) < -1e-10*gross:
        if max_multiple_m3 is not None:
            raise ValueError("unresolved sweep_coverage, inspect without max_multiple_m3")
        return dict(**report,status="unresolved",failure=dict(reason="negative_volume"))
    volumes = [max(0.,exact[k]) for k in range(1,depth+1)]
    multiple = fsum(volumes[1:])
    if max_multiple_m3 is not None:
        report["max_multiple_m3"] = max_multiple_m3
        if multiple>max_multiple_m3:
            raise ValueError(f"multiple sweep coverage {multiple} m3 exceeds {max_multiple_m3} m3")
    return dict(**report,status="resolved",by_multiplicity_m3=volumes,
                union_m3=fsum(volumes),multiple_m3=multiple)
