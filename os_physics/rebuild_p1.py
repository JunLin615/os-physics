"""Register P1 fields and labelled boundary traces on a non-nested solid."""
from itertools import combinations

import numpy as np

from . import _remap
from .overlap import _clip


def _indices(rows, width, n):
    ids = np.asarray(rows)
    if (ids.ndim != 2 or ids.shape[1] != width or ids.dtype.kind not in 'iu'
            or not ids.size or ids.min() < 0 or ids.max() >= n):
        raise ValueError("invalid local P1 connectivity")
    return ids


def _geometry(mesh, capacity):
    points = np.asarray(mesh["nodes_m"], float)
    cells = _indices(mesh["tetrahedra"], 4, len(points))
    if (points.shape != (len(points),3) or not np.isfinite(points).all()
            or len(np.unique(points,axis=0)) != len(points)
            or len(np.unique(cells)) != len(points)):
        raise ValueError("expected unique finite connected xyz nodes")
    regions = mesh["cell_regions"]
    if len(regions) != len(cells) or set(regions)-set(capacity):
        raise ValueError("specify a known material for each tetrahedron")
    sides = {}
    for cell in cells:
        for a,b,c in combinations(sorted(cell),3):
            d = next(i for i in cell if i not in (a,b,c))
            u,v,w = points[[b,c,d]]-points[a]
            sign = np.sign(np.cross(u,v) @ w)
            key = (a,b,c)
            if not sign or (key in sides and sides[key] != -sign):
                raise ValueError("degenerate or inconsistent incident tetrahedra")
            sides[key] = 0 if key in sides else sign
    patches = {}
    for label, rows in mesh["faces"].items():
        tri = _indices(rows,3,len(points))
        keys = {tuple(sorted(t)) for t in tri}
        if len(keys) != len(tri) or not all(sides.get(k) for k in keys):
            raise ValueError("use distinct exterior triangles per label")
        patches[label] = points[tri]
    return patches


def _trace(old, new, tolerance):
    def areas(tri):
        return np.linalg.norm(np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]),axis=1)/2

    a, b = areas(old), areas(new)
    left, right = np.zeros_like(a), np.zeros_like(b)
    for i, face in enumerate(old):
        normal = np.cross(face[1]-face[0],face[2]-face[0])/(2*a[i])
        axis = np.argmax(abs(normal))
        plane = np.delete(face-face[0],axis,axis=1)
        rel = new-face[0]
        scale = np.max(abs(face-face[0]))
        for j in np.flatnonzero(np.max(abs(rel @ normal),axis=1) <= 1e-10*scale):
            area = sum(v for v,_ in _clip(plane,np.delete(rel[j],axis,axis=1)))/abs(normal[axis])
            left[i] += area
            right[j] += area
    error = max(np.max(abs(left/a-1)),np.max(abs(right/b-1)))
    if not error <= tolerance:
        raise ValueError("changed boundary footprint")
    return dict(source_m2=float(a.sum()),target_m2=float(b.sum()),max_relative_error=float(error))


def solve(*, reference, rebuilt, temperature_K, displacement_m, capacity_J_m3K,
          reference_K, coverage_rtol=1e-8):
    """Transfer fields between conforming partitions of the same labelled domain."""
    frame = reference["frame"]
    if (not isinstance(frame,str) or not frame.strip() or rebuilt["frame"] != frame
            or not 0 <= coverage_rtol < 1 or not 0 < reference_K < np.inf):
        raise ValueError("require common frame, positive reference_K and coverage_rtol in [0,1)")
    u = np.asarray(displacement_m,float)
    if u.shape != (len(reference["nodes_m"]),3) or not np.isfinite(u).all():
        raise ValueError("give finite nodal displacement vectors")
    old, new = (_geometry(m,capacity_J_m3K) for m in (reference,rebuilt))
    if old.keys() != new.keys() or set(reference["cell_regions"]) != set(rebuilt["cell_regions"]):
        raise ValueError("retain face and material labels")
    patches = {k:_trace(old[k],new[k],coverage_rtol) for k in old}
    def normalized(m):
        return dict(m,nodes_m=np.asarray(m["nodes_m"],float).tolist())

    result = _remap.project(normalized(reference),normalized(rebuilt),temperature_K,
                            capacity_J_m3K,reference_K,
                            coverage_rtol,displacement=u)
    return dict(frame=frame,patches=patches,**result)
