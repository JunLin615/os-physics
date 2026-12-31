"""Continuous spatial cuts and translation-only material gap windows."""
import numpy as np

from . import follower_contact as contact
from .overlap import TRIANGLE_RULE


def report(skins,search):
    """Measure positive-area closed regions without changing friction memory."""
    from ._contact_envelope import envelope,_split
    if any(law.get("competition")!="minimum_gap"
           for options in search.values() for law in options.values()):
        raise ValueError("front requires minimum_gap pairs")
    patches = []
    for source,options in search.items():
        skin = skins[source]
        for lane,(fraction,targets) in enumerate(contact._lanes(options)):
            for i,t in enumerate(skin["tri"]):
                for poly,gap in envelope(t,skin["n"][i],skins,targets,np.eye(3)):
                    if gap is None or min(poly @ gap)>0:
                        continue
                    closed,_ = _split(poly,-gap)
                    if closed is None:
                        continue
                    area = sum(abs(np.linalg.det(closed[[0,j,j+1]]))
                               for j in range(1,len(closed)-1))*fraction*skin["area"][i]
                    if area>0:
                        patches.append(dict(source=source,lane=lane,face=i,area_m2=float(area),
                                            shape=closed.tolist(),vertices_m=(closed @ t).tolist(),
                                            gap_m=(closed @ gap).tolist()))
    return dict(closed_m2=sum(p["area_m2"] for p in patches),patches=patches)


def _grid(levels):
    """Dyadic material subdivision once, before the first return map."""
    triangles = [np.eye(3)]
    for _ in range(levels):
        refined = []
        for a,b,c in triangles:
            x,y,z = (a+b)/2,(b+c)/2,(c+a)/2
            refined.extend([np.array(t) for t in ((a,x,z),(x,b,y),(y,c,z),(x,y,z))])
        triangles = refined
    return triangles


def seed(rows,search,levels,reference=None,limit=None):
    """Limit panel diameters on physical reference faces before chart projection."""
    grids = {}
    remaining = limit["budget"] if limit else None
    result = {}
    for name in search:
        result[name] = []
        for i in range(len(rows[name])):
            depth = levels
            if limit:
                tri = np.asarray(reference[name][i],float)
                length = max(np.linalg.norm(tri-np.roll(tri,1,axis=0),axis=1))
                if not np.isfinite(length):
                    raise ValueError("nonfinite reference edge")
                depth = 0
                while length>limit["edge_m"]:
                    length *= .5
                    depth += 1
                depth = max(levels,depth)
                if depth>=remaining.bit_length() or 4**depth>remaining:
                    raise ValueError("front_seed budget exceeded on reference triangles")
                remaining -= 4**depth
            if depth not in grids:
                grids[depth] = _grid(depth)
            result[name].append(grids[depth])
    return result


def integrate(contact):
    """Separate pressure, conduction and Coulomb work on the actual split rule."""
    values = dict(normal_N=0.,conduction_to_source_W=0.,sliding_m2=0.,
                  sticking_m2=0.,slip_J=0.,wear_m3=0.)
    for s in contact["samples"]:
        values["conduction_to_source_W"] += s.get("heat_W",0.)
        values["normal_N"] += s["area_m2"]*s.get("pressure_Pa",0.)
        if "sliding" in s:
            values["sliding_m2" if s["sliding"] else "sticking_m2"] += s["area_m2"]
            values["slip_J"] += s["slip_work_J"]
            values["wear_m3"] += s.get("wear_m3",0.)
    return values


def _window(delta,targets):
    # For a fixed candidate set the minimum of affine gaps is concave.
    # The open times are the intersection of all strict positive half lines.
    lo,hi = 0.,1.
    for t,n,dual,reach in targets:
        d = delta-t
        uv = d @ dual
        gap = d @ n
        edges = np.column_stack((1-uv.sum(axis=1),uv))+1e-12
        checks = np.column_stack((edges,reach+gap,reach-gap))
        if np.any(checks.max(axis=0)<0):
            continue
        if checks.min()<0:
            raise ValueError("window search needs fixed projection and reach membership")
        a,b = gap
        if max(a,b)<=0:
            hi = 0.
        elif a<=0:
            lo = max(lo,a/(a-b))
        elif b<=0:
            hi = min(hi,a/(a-b))
    if 0<lo<hi<1:
        return lo,hi


def windows(args,options,duration,count):
    from .partition_contact import _patches
    from ._partition_skin import translate
    mesh,trace,lookup,C = args[:4]
    initial,fixed,fields = args[6],args[9],args[15]
    x = np.asarray(mesh["nodes_m"],float)
    if (len(fixed)!=x.size or options.get("carry") or any("memory" in v for v in fields.values())
            or any(options.get(k) is not None for k in ("rotations","start_rotations"))):
        raise ValueError("window search requires fully fixed static translations without carry")
    cells = np.asarray(mesh["tetrahedra"])
    rows,_ = _patches(mesh,options["skins"],lookup,cells,x)
    ids = np.empty(len(C),int)
    ids[trace] = cells
    search = contact._search(options["skins"],options["pairs"],allow_friction=True)
    poses = options.get("translations_m")
    if poses is None or len(poses)!=count:
        raise ValueError("give translations at each window endpoint")
    start = options.get("start_m")
    a = x+translate(mesh,poses[0] if start is None else start)
    for index,pose in enumerate(poses):
        b = x+translate(mesh,pose)
        skins = {k:contact._skin(v,a[ids],initial) for k,v in rows.items()}
        for source,options_by_target in search.items():
            for _,subset in contact._lanes(options_by_target):
                for i,tri in enumerate(skins[source]["tri"]):
                    normal = skins[source]["n"][i]
                    targets = []
                    for name,law in subset.items():
                        skin = skins[name]
                        for j,n in enumerate(skin["n"]):
                            if n @ normal<0:
                                node = ids[rows[name][j,0]]
                                targets.append((np.stack([a[node],b[node]]),n,skin["dual"][j],law["search_m"]))
                    for w in TRIANGLE_RULE:
                        span = _window(np.stack([w @ tri,w @ b[ids[rows[source][i]]]]),targets)
                        if span is not None:
                            yield tuple((index+u)*(duration/count) for u in span)
        a = b
