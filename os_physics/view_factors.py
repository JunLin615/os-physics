"""Diffuse first-hit exchange for small triangulated cavities."""

from collections import Counter

import numpy as np
from scipy.stats import qmc


def _hits(start, rays, source, triangles, normals, frames, allow_escape):
    distance = np.full(len(start), np.inf)
    target = np.full(len(start), -1)
    for j, tri in enumerate(triangles):
        if j == source:
            continue
        dot = rays @ normals[j]
        t = np.divide((tri[0]-start) @ normals[j], dot,
                      out=np.zeros_like(dot), where=abs(dot) > 1e-14)
        ids = np.flatnonzero((t > 0) & (t < distance))
        if not len(ids):
            continue
        points = start[ids] - tri[0] + t[ids, None]*rays[ids]
        uv = points @ frames[j]
        hits = ids[(uv.min(axis=1) >= -1e-12) & (uv.sum(axis=1) <= 1+1e-12)]
        distance[hits] = t[hits]
        target[hits] = j
    hit = target >= 0
    if (not allow_escape and not hit.all()) or np.any((rays[hit] * normals[target[hit]]).sum(axis=1) >= 0):
        raise ValueError("ray escaped or struck back face, check closed inward winding")
    return target


def _balance(area, raw):
    # Diagonal scaling preserves zero visibility and symmetric exchange.
    af = area[:, None]*raw
    exchange = (af+af.T)/2
    for _ in range(1000):
        total = exchange.sum(axis=1)
        if np.max(abs(total/area-1)) < 2e-13:
            return exchange/area[:, None]
        scale = np.sqrt(area/total)
        exchange *= np.outer(scale, scale)
    raise ValueError("unresolved reciprocal balance, refine rays or check geometry")


def solve(*, frame, vertices_m, triangles, patch, power=10, seed=0, method="rays", allow_escape=False,
          port_directions=None):
    """patch[i] is the zero-based thermal patch of inward triangle i."""
    v = np.asarray(vertices_m, float)
    ids = np.asarray(triangles)
    groups = np.asarray(patch)
    if (not isinstance(frame, str) or not frame.strip() or v.ndim != 2 or v.shape[1] != 3
            or not np.isfinite(v).all() or ids.ndim != 2 or ids.shape[1] != 3
            or not len(ids) or ids.dtype.kind not in 'iu' or ids.min() < 0 or ids.max() >= len(v)):
        raise ValueError("provide a frame, finite xyz vertices and valid triangle indices")
    if (groups.shape != (len(ids),) or groups.dtype.kind not in 'iu'
            or not np.array_equal(np.unique(groups), np.arange(len(np.unique(groups))))):
        raise ValueError("provide consecutive zero-based patch indices")
    if type(power) is not int or not 1 <= power <= 24 or type(seed) is not int or seed < 0:
        raise ValueError("integer power in 1..24 and nonnegative integer seed required")
    edges = Counter((a,b) for row in ids for a,b in zip(row, np.roll(row,-1)))
    if type(allow_escape) is not bool or (allow_escape and method != "rays"):
        raise ValueError("use boolean allow_escape with rays for an open cavity")
    if any(n != 1 or (not allow_escape and (b,a) not in edges) for (a,b),n in edges.items()):
        raise ValueError("expected closed oriented manifold edges")
    tri = v[ids]
    sides = tri[:,1:] - tri[:,:1]
    cross = np.cross(sides[:,0], sides[:,1])
    length = np.linalg.norm(cross, axis=1)
    if np.any(length <= 1e-12*np.linalg.norm(sides, axis=2).max(axis=1)**2):
        raise ValueError("degenerate triangle")
    normals = cross/length[:,None]
    frames = np.linalg.pinv(sides)
    area = np.bincount(groups, weights=length/2)
    if port_directions is not None and not allow_escape:
        raise ValueError("port_directions requires allow_escape")
    if method == "contour":
        from ._contour import factors
        raw = factors(v, ids, groups, normals, area)
        fine = _balance(area, raw)
        return dict(frame=frame, area_m2=area.tolist(), method=method,
                    raw_view_factors=raw.tolist(), view_factors=fine.tolist(),
                    max_closure_error=float(abs(raw.sum(axis=1)-1).max()),
                    max_correction=float(abs(raw-fine).max()))
    if method != "rays":
        raise ValueError("choose rays or contour")
    counts = np.zeros((2,len(area),len(area)))
    if port_directions is not None:
        axes = np.asarray(port_directions, float)
        if (not allow_escape or axes.ndim != 2 or axes.shape[1] != 3 or not len(axes)
                or not np.isfinite(axes).all()):
            raise ValueError("port_directions needs open rays and finite xyz directions")
        norms = np.linalg.norm(axes, axis=1)
        if min(norms) <= 0 or not np.isfinite(norms).all():
            raise ValueError("nonzero port_directions required")
        axes = axes/norms[:, None]
        if np.any(np.triu(axes @ axes.T, 1) >= 1-1e-14):
            raise ValueError("distinct port_directions required")
        ports = np.zeros((2, len(area), len(axes)))
    count = 2**power
    for i,(face,g) in enumerate(zip(tri,groups)):
        sampler = qmc.Sobol(4, scramble=True, seed=seed+i)
        tangent = sides[i,0]/np.linalg.norm(sides[i,0])
        transverse = np.cross(normals[i],tangent)
        batch = min(4096, count//2)
        for offset in range(0,count,batch):
            u,w,r,a = sampler.random(batch).T
            start = face[0]+np.sqrt(u[:,None])*(sides[i,0]+w[:,None]*(face[2]-face[1]))
            angle = 2*np.pi*a[:,None]
            rays = (np.sqrt(1-r[:,None])*normals[i] + np.sqrt(r[:,None]) *
                    (np.cos(angle)*tangent+np.sin(angle)*transverse))
            hit = _hits(start,rays,i,tri,normals,frames,allow_escape)
            if port_directions is not None:
                zone = np.argmax(rays[hit < 0] @ axes.T, axis=1)
                ports[int(offset >= count//2), g] += length[i]/2*np.bincount(zone, minlength=len(axes))
            hit = hit[hit >= 0]
            counts[int(offset >= count//2),g] += length[i]/2*np.bincount(groups[hit], minlength=len(area))
    raw = counts.sum(axis=0)/count/area[:,None]
    audit = {}
    if allow_escape:
        # Scale reciprocal exchanges and measured escape together. The
        # black surroundings have unconstrained effective receiving area.
        escape = area*np.maximum(0, 1-raw.sum(axis=1))
        escape[escape < 1e-14*area] = 0
        exchange = (area[:, None]*raw + area*raw.T)/2
        audit["raw_escape"] = (escape/area).tolist()
        for _ in range(1000):
            total = exchange.sum(axis=1)+escape
            if np.max(abs(total/area-1)) < 2e-13:
                break
            scale = np.sqrt(area/total)
            exchange *= np.outer(scale, scale)
            escape *= scale
        else:
            raise ValueError("unresolved open view factors, refine rays or check geometry")
        fine = exchange/area[:, None]
        audit["escape"] = (escape/area).tolist()
        if port_directions is not None:
            raw_ports = ports.sum(axis=0)/count/area[:, None]
            total = raw_ports.sum(axis=1, keepdims=True)
            split = np.divide(raw_ports, total, where=total > 0, out=np.zeros_like(raw_ports))
            audit.update(port_directions=axes.tolist(), raw_port_escape=raw_ports.tolist(),
                         port_escape=(split*escape[:, None]/area[:, None]).tolist(),
                         max_port_half_change=float(abs(raw_ports-2*ports[0]/count/area[:, None]).max()))
    else:
        fine = _balance(area, raw)
    return dict(frame=frame, area_m2=area.tolist(), rays_per_triangle=count, seed=seed, **audit,
                raw_view_factors=raw.tolist(), view_factors=fine.tolist(),
                max_half_change=float(abs(raw-2*counts[0]/count/area[:,None]).max()),
                max_correction=float(abs(raw-fine).max()))
