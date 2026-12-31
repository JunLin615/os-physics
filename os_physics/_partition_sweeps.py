"""Pairwise volume audit of accepted radial gauge paths."""
from math import fsum
from typing import NamedTuple

import numpy as np

from .field_store import _box_index


class _Wedge(NamedTuple):
    group: str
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


def _intersection(a,b):
    from .voxel import _integrate

    # Scale both wedges into one enclosing unit cube. Planes are positive
    # inside. Voxel integration enumerates feasible triple-plane vertices.
    lo = np.minimum(a.lo,b.lo)
    extent = np.maximum(a.hi,b.hi)-lo
    length = max(extent)
    mid = lo+extent/2
    planes = []
    for part in (a,b):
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
