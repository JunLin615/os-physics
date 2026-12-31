"""Projected triangle overlap along the quadratic solid midpoint trajectory."""
from collections import deque

import numpy as np

from ._pulse_closure import normals
from ._pulse_area import _partition, _shared, TRIANGLE_RULE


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


def _fraction_change(first, second):
    """L1 change of one partner's share on a unit source chart."""
    # Each list is a disjoint triangulation. Integrate f+g-2 min(f,g)
    # so that equal areas moving across the face still register.
    def area(cell):
        return sum(abs(np.linalg.det(cell[[0,r-1,r]])) for r in range(2,len(cell)))

    difference = sum(area(cell)/count for cell,count in first+second)
    for cell,count in first:
        # Columns test the barycentric edge half-spaces of this triangle.
        # Avoid inverting a possibly very thin clipped tile.
        det = np.linalg.det(cell)
        if not det:
            continue
        planes = np.sign(det)*np.cross(cell,np.roll(cell,-1,axis=0)).T
        planes /= np.maximum(abs(planes).max(axis=0),np.finfo(float).tiny)
        for other,shares in second:
            common, _ = _partition(other,planes)
            if common is not None:
                difference -= 2*area(common)/max(count,shares)
    return float(max(0.,difference))


def _effective(x, patches, directions, law, front, chart=None):
    """Witness the same clipped, loaded partners as the actual search."""
    states = set()
    for i,j,k,n,_,L,R,count in _shared(x,patches,directions,law,front):
        if chart is not None:
            chart.setdefault((i,j,k),[]).append((L,count))
        patch = patches[i]
        left, right = x[patch["faces"][j]], x[patch["other"][k]]
        gap = TRIANGLE_RULE @ (L @ left-R @ right) @ n
        for loaded in gap < law[4,i]/law[0,i]-law[3,i]:
            states.add((i,j,k,count,bool(loaded)))
    return states


def _depth_turns(path,patches,directions,common,visible):
    """Relative depth extrema of target vertices on the reference normal."""
    # For parallel translating layers these are turns of their depth
    # difference. For rotating faces they only suggest additional probes.
    turns = set()
    for i,j,k in {state[:3] for state in common}:
        faces = patches[i]["other"]
        for other in visible.get((i,j),set())-{k}:
            difference = path[:,faces[k],None,:]-path[:,None,faces[other],:]
            a,c,b = difference @ directions[i]
            left,right = c-a,b-c
            take = ((left<0)&(right>0)) | ((left>0)&(right<0))
            turns.update((left[take]/(left[take]-right[take])).tolist())
    return turns


def audit(mount, steps, event_s, budget, *, movement=None):
    """Return pair intervals and the first hidden opposite-state witness."""
    patches = mount["preload"]["patches"]
    directions = normals(mount["structure"],patches)
    ref = np.asarray(mount["structure"]["nodes_m"])+mount["preload"]["displacement_m"]
    state = mount["restart"]["state"] if mount.get("restart") is not None else mount.get("initial") or {}
    law = np.array([[p["kn_Pa_m"],0.,0.,p.get("gap_m",0.),p.get("preload_Pa",0.)]
                    for p in patches]).T
    front = mount["stops"].get("layers") == "front"
    start = ref+state.get("relative_m",0.)
    t = state.get("time_s",0.)
    cut = None
    report = []
    for step in steps:
        dt = step["time_s"]-t
        end = ref+step["relative_m"]
        control = end-.5*dt*np.asarray(step["velocity_m_s"])
        path = np.array([start+step["projection_m"],control,end])
        def partners(face):
            g = step[face]["geometry"]
            return set(zip(g["patch"],g["source"],g["target"],g["multiplicity"],
                           [p>0 for p in step[face]["pressure_Pa"]]))
        before, after = partners("entry_stops"), partners("stops")
        visible = {}
        probes = set(np.linspace(0.,1.,min(16,budget)+1).tolist()[1:-1])
        for i, patch in enumerate(patches):
            for j, left in enumerate(patch["faces"]):
                for k, right in enumerate(patch["other"]):
                    key = i,j,k
                    spans = partition(path[:,[left,right]],directions[i],event_s/dt,budget)
                    for lo,hi,status in spans:
                        report.append(dict(pair=list(key), start_s=t+dt*lo,
                                           end_s=t+dt*hi, status=status))
                        if front and status != "apart":
                            visible.setdefault((i,j),set()).add(k)
                        if status != "unknown" and dt*(hi-lo) > event_s:
                            probes.add((lo+hi)/2)
        # Pure projected overlap can persist behind a closer layer.
        # Require an actual change of selected, loaded partner state.
        def witnesses():
            yield from sorted(probes)
            if front:
                turns = _depth_turns(path,patches,directions,before & after,visible)
                yield from sorted(turns-probes)

        if movement is not None:
            origin = {}
            _effective(path[0],patches,directions,law,front,origin)
            peak = dict(start_s=t,end_s=step["time_s"],fraction=0.,pair=None,time_s=None)
            movement.append(peak)
        for u in witnesses() if movement is None else [*witnesses(),1.]:
            near_end = min(u,1-u)*dt <= event_s
            if near_end and movement is None:
                continue
            point = (1-u)**2*path[0]+2*u*(1-u)*control+u*u*end
            chart = {} if movement is not None else None
            current = _effective(point,patches,directions,law,front,chart)
            if movement is not None:
                # Entry and loss are already discrete events. Here refine
                # continuous redistribution among persistent partners.
                for key in sorted(origin.keys() & chart.keys()):
                    fraction = _fraction_change(origin[key],chart[key])
                    if fraction > peak["fraction"]:
                        peak.update(fraction=fraction,pair=list(key),time_s=t+dt*u)
                if near_end:
                    continue
            hidden = (current-before-after) | ((before & after)-current)
            if hidden:
                witness = t+dt*u
                if cut is None or witness < cut:
                    cut = witness
                if movement is None:
                    break
        t, start = step["time_s"], end
    return report, cut
