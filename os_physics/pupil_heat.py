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


def deposit(points, faces, origin, axes, pitch, absorbed, clearance, blockers=(), *, probes=None, row_start=0, loads_needed=True):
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
        if not polygon.intersects(box(-.5,row_start-.5,absorbed.shape[1]-.5,row_start+absorbed.shape[0]-.5)):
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
        cell = box(x-.5,row_start+y-.5,x+.5,row_start+y+.5)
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
                    if probes is not None:
                        probes.extend((y,x,i,row) for row in _samples(part,inv,1.))
                    if loads_needed and absorbed[y,x]:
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

def coherent(record,plane,probes,hits,axes,shape,*,modes=None):
    """Project reflected field onto the constant mode over each entire incident cell."""
    from .export import render_hit
    wavelength = plane["wavelength_nm"]*1e-9
    if plane.get("n",1)!=1 or not 0<wavelength<np.inf:
        raise ValueError("use a positive vacuum wavelength")
    normal = np.cross(*axes)
    amplitude = np.zeros(shape,complex)
    temperature = np.zeros(shape)
    area = np.zeros(shape)
    largest = 0.
    facets = set()
    seams = 0
    for (y,x,i,row),hit in zip(probes,hits,strict=True):
        triangles = record["scene"]["objects"][0]["triangles"]
        xyz = np.array(record["fields"][hit["id"]]["points_m"],float)
        a,b,c = xyz[triangles[i]]
        if hit["triangle"]!=i:
            # Native CAD seam vertices may differ from welded mesh points.
            # Require the same 3D point on a common edge, using the integration
            # facet's normal for its one-sided phase.
            other = xyz[triangles[hit["triangle"]]]
            if (min(row[:3])>1e-10 or min(hit["weights"])>1e-10 or
                    (np.linalg.norm(xyz[triangles[i]][:,None]-other,axis=2).min(axis=1)<1e-14).sum()<2):
                raise ValueError("Render and projected footprint disagree on visible triangle")
            seams += 1
        direction = np.cross(b-a,c-a)
        direction /= np.linalg.norm(direction)
        sample = render_hit(record,hit)
        error = np.linalg.norm((row[:3]@np.array([a,b,c])-sample["reference_m"]))
        if error>1e-10 or direction@normal<=0:
            raise ValueError("check quadrature ray registration and orientation")
        largest = max(largest,float(error))
        height = (direction@sample["residual_m"])*(direction@normal)
        phase = np.exp(-4j*np.pi*height/wavelength)
        amplitude[y,x] += row[3]*phase
        if modes is not None:
            modes.setdefault((y,x),[]).append((row[3],phase,i,row[:3]))
        temperature[y,x] += row[3]*sample["temperature_K"]
        area[y,x] += row[3]
        facets.add(i)
    outgoing = dict(plane)
    for key in ("ex","ey"):
        parts = np.asarray(plane[key],float)
        if parts.shape!=(*shape,2) or not np.isfinite(parts).all():
            raise ValueError("supply finite real and imaginary components")
        wave = (parts[...,0]+1j*parts[...,1])*amplitude
        outgoing[key] = np.stack([wave.real,wave.imag],axis=-1).tolist()
    return dict(plane=outgoing,identity=record["identity"],frame=record["frame"],
                source=record["source"],time_s=record["time_s"],triangle_count=len(facets),
                quadrature_count=len(probes),seam_hits=seams,max_grid_error_m=largest,
                phase_rad=np.where(abs(amplitude)>0,np.angle(amplitude),None).tolist(),
                temperature_K=np.where(area>0,temperature/np.where(area>0,area,1),None).tolist(),
                mode_fraction=(abs(amplitude)**2).tolist())


def mean_temperature(heat, faces, probes, shape):
    """Integrate the quadratic trace over visible portions of each pixel."""
    vertices = np.asarray(heat["temperature_K"])
    mid = dict(zip(map(tuple,heat["mid_edges"]),heat["mid_temperature_K"],strict=True))
    energy = np.zeros(shape)
    area = np.zeros(shape)
    for y,x,i,row in probes:
        face = faces[i]
        w = np.asarray(row[:3])
        value = (w*(2*w-1))@vertices[list(face)]
        for a,b in combinations(range(3),2):
            value += 4*w[a]*w[b]*mid[tuple(sorted((face[a],face[b])))]
        area[y,x] += row[3]
        energy[y,x] += row[3]*value
    return np.where(area>0,energy/np.where(area>0,area,1),None).tolist()


def change_basis(amplitudes, weights):
    """Involutive Householder transform between weighted point and cell modes."""
    a = np.asarray(amplitudes,complex)
    w = np.asarray(weights,float)
    if (w.ndim!=1 or not len(w) or a.shape[0]!=len(w) or np.any(w<0)
            or not np.isfinite(a).all() or not abs(w.sum()-1)<1e-10):
        raise ValueError("one normalized area weight per finite amplitude")
    # First mode is the constant field. Negative sign on the complement
    # avoids cancellation as the first quadrature weight approaches one.
    v = np.sqrt(w/w.sum())
    v[0] += 1
    v /= np.linalg.norm(v)
    return (2*np.multiply.outer(v,np.tensordot(v,a,axes=1))-a)
