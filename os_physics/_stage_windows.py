"""Projected triangle overlap along the quadratic solid midpoint trajectory."""
from collections import deque

import numpy as np

from ._pulse_closure import normals


def _classify(path, reference):
    # Differences are quadratic Bézier curves. Each cross product lies in
    # the convex hull of all nine pairs of control-vector cross products.
    edge = np.roll(path, -1, axis=2)-path
    raw = np.cross(edge[:,None,:,0], edge[None,:,:,1]).reshape(9,2,3)
    centre = raw.mean(axis=0)
    radius = np.linalg.norm(raw-centre, axis=-1).max(axis=0)
    projection = centre @ reference
    if np.any(abs(projection) <= radius):
        return "unknown"
    winding = np.sign(projection)
    length = np.linalg.norm(centre, axis=-1)
    unit = centre * (winding/length)[:,None]
    # Normalization moves a vector by at most twice the relative error.
    # The dot of unit normals must stay positive for the projection law.
    error = 2*np.sum(radius/length)
    if unit[0] @ unit[1] <= error:
        return "unknown"
    ray = path[:,::-1,None,:,:]-path[:,:,:,None,:]
    cross = np.cross(edge[:,None,:,:,None,:], ray[None])
    side = (cross @ unit.sum(axis=0))*winding[:,None,None]
    margin = error*np.linalg.norm(cross,axis=-1)
    # For each face edge at least one opposite vertex must lie inside.
    if np.any((side+margin).max(axis=(0,1,4)) < 0):
        return "apart"
    if np.all((side-margin).min(axis=(0,1)).max(axis=-1) > 0):
        return "overlap"
    return "unknown"


def partition(path, reference, resolution, budget):
    """Breadth-first subdivision, preserving ambiguous leaves on exhaustion."""
    queue = deque([(0.,1.,path)])
    leaves = []
    while queue:
        lo, hi, arc = queue.popleft()
        status = _classify(arc,reference)
        mid = (lo+hi)/2
        if status == "unknown" and budget > 1 and hi-lo > resolution and lo < mid < hi:
            a, c, b = arc
            left, right = (a+c)/2, (c+b)/2
            vertex = (left+right)/2
            queue.extend([(lo,mid,np.array([a,left,vertex])),
                          (mid,hi,np.array([vertex,right,b]))])
            budget -= 1
        else:
            leaves.append((lo,hi,status))
    spans = []
    for lo,hi,status in sorted(leaves):
        if spans and spans[-1][2] == status:
            spans[-1][1] = hi
        else:
            spans.append([lo,hi,status])
    return spans


def audit(mount, steps, event_s, budget):
    """Return pair intervals and the first hidden opposite-state witness."""
    patches = mount["preload"]["patches"]
    directions = normals(mount["structure"],patches)
    ref = np.asarray(mount["structure"]["nodes_m"])+mount["preload"]["displacement_m"]
    state = mount["restart"]["state"] if "restart" in mount else mount.get("initial") or {}
    start = ref+state.get("relative_m",0.)
    t = state.get("time_s",0.)
    cut = None
    report = []
    for step in steps:
        dt = step["time_s"]-t
        end = ref+step["relative_m"]
        control = end-.5*dt*np.asarray(step["velocity_m_s"])
        path = np.array([start+step["projection_m"],control,end])
        def pairs(face):
            g = step[face]["geometry"]
            return set(zip(g["patch"],g["source"],g["target"]))
        before, after = pairs("entry_stops"), pairs("stops")
        for i, patch in enumerate(patches):
            for j, left in enumerate(patch["faces"]):
                for k, right in enumerate(patch["other"]):
                    key = i,j,k
                    spans = partition(path[:,[left,right]],directions[i],event_s/dt,budget)
                    for lo,hi,status in spans:
                        report.append(dict(pair=list(key), start_s=t+dt*lo,
                                           end_s=t+dt*hi, status=status))
                        if (status != "unknown" and dt*(hi-lo) > event_s
                                and (key in before) == (key in after)
                                and (status == "overlap") != (key in before)):
                            witness = t+dt*(lo+hi)/2
                            if cut is None or witness < cut:
                                cut = witness
        t, start = step["time_s"], end
    return report, cut
