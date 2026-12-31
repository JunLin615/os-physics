"""Visible rectangular footprints and local thermal bisection on a fixed CAD skin."""
from itertools import combinations
import numpy as np


def _front(poly, difference):
    """Clip a convex polygon to the half plane difference(x,y) >= 0."""
    from shapely.geometry import Polygon
    vertices = np.asarray(poly.exterior.coords)
    depth = vertices @ difference[:2]+difference[2]
    points = []
    for a,b,x,y in zip(vertices,vertices[1:],depth,depth[1:]):
        if x>=0:
            points.append(a)
        if (x>=0)!=(y>=0):
            points.append(a+(b-a)*(x/(x-y)))
    return Polygon(points) if len(points)>=3 else Polygon()


def _samples(region, inverse, watts):
    from shapely import constrained_delaunay_triangles
    # Degree-two rule for consistent P2 boundary loads, including holes.
    for piece in constrained_delaunay_triangles(region).geoms:
        xy = np.array(piece.exterior.coords[:3])
        bary = np.column_stack((xy,np.ones(3))) @ inverse
        for row in (np.eye(3)/2+1/6)@bary:
            yield [*row.tolist(),float(piece.area*watts/3)]


def deposit(points, faces, origin, axes, pitch, absorbed, clearance, blockers=()):
    """Coordinates in metres. Project into cell units before polygon operations."""
    from shapely.geometry import Polygon, box
    from shapely import get_parts
    basis = np.array([*axes,np.cross(*axes)])
    if not np.allclose(basis@basis.T,np.eye(3),atol=1e-10,rtol=0) or np.any(np.asarray(pitch)<=0):
        raise ValueError("require orthonormal pupil axes and positive pitch")
    candidates = []
    for i,xyz in enumerate([*np.asarray(points)[faces],*blockers]):
        uvw = (np.asarray(xyz)-origin)@basis.T
        xy = uvw[:,:2]/pitch
        normal = np.cross(uvw[1]-uvw[0],uvw[2]-uvw[0])[2]
        if normal==0 or (i<len(faces) and normal<0):
            continue
        polygon = Polygon(xy)
        if not polygon.intersects(box(-.5,-.5,absorbed.shape[1]-.5,absorbed.shape[0]-.5)):
            continue
        inverse = np.linalg.inv(np.column_stack((xy,np.ones(3))))
        depth = inverse@uvw[:,2]
        if uvw[:,2].max()>=clearance:
            polygon = _front(polygon,np.array([0.,0.,clearance])-depth)
        candidates.append((i,polygon,inverse,depth))
    samples = {}
    power = np.zeros(len(faces))
    coverage = np.zeros_like(absorbed,dtype=float)
    for y,x in np.ndindex(absorbed.shape):
        cell = box(x-.5,y-.5,x+.5,y+.5)
        local = [(i,p.intersection(cell),inv,d) for i,p,inv,d in candidates if p.intersects(cell)]
        for i,patch,inv,d in local:
            if i>=len(faces) or not patch.area:
                continue
            visible = patch
            for j,other,_,height in local:
                if i==j or not other.area or not visible.intersects(other):
                    continue
                if np.array_equal(height,d) and j>i:
                    continue
                visible = visible.difference(_front(other,height-d))
            for part in get_parts(visible):
                if part.area:
                    coverage[y,x] += part.area
                    power[i] += part.area*absorbed[y,x]
                    if absorbed[y,x]:
                        samples.setdefault(i,[]).extend(_samples(part,inv,absorbed[y,x]))
    loads = [dict(faces=[list(map(int,faces[i]))],samples_W=s) for i,s in samples.items()]
    return loads,power,coverage


def refine(mesh,thermal,faces,marked,rounds):
    """Bisect longest edges of illuminated triangles through all incident cells."""
    if type(rounds)!=int or rounds<0 or (rounds and thermal.get("contacts")):
        raise ValueError("use nonnegative refinement rounds without thermal contacts")
    nodes = list(map(np.array,mesh["nodes_m"]))
    cells = [(i,list(c)) for i,c in enumerate(mesh["tetrahedra"])]
    skin = [(i,list(map(int,f))) for i,f in enumerate(faces)]
    fields = dict(thermal)
    for name in ("fluxes","baths"):
        fields[name] = [dict(s) for s in thermal.get(name,())]

    def split(rows):
        for key,row in rows:
            if a in row and b in row:
                yield key,[mid if k==a else k for k in row]
                yield key,[mid if k==b else k for k in row]
            else:
                yield key,row

    for _ in range(rounds):
        edges = {max(combinations(sorted(f),2),key=lambda e:np.linalg.norm(nodes[e[0]]-nodes[e[1]]))
                 for i,f in skin if i in marked}
        for a,b in sorted(edges):
            mid = len(nodes)
            nodes.append((nodes[a]+nodes[b])/2)
            cells = list(split(cells))
            skin = list(split(skin))
            for spec in fields["fluxes"]+fields["baths"]:
                if "samples_W" in spec:
                    raise ValueError("remap sampled background flux before bisection")
                spec["faces"] = [f for _,f in split(enumerate(spec["faces"]))]
    parents = [i for i,_ in cells]
    if "generation_W_m3" in fields:
        fields["generation_W_m3"] = np.broadcast_to(fields["generation_W_m3"],
            (len(mesh["tetrahedra"]),))[parents].tolist()
    grid = dict(nodes_m=np.array(nodes).tolist(),tetrahedra=[c for _,c in cells],
                material_ids=np.asarray(mesh["material_ids"])[parents].tolist())
    return grid,fields,parents,skin
