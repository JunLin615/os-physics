"""Follow labelled exterior facets through generated P1 layer cuts."""
from itertools import combinations

import numpy as np


def accepts(pair,label):
    body,names = pair
    return label[0]==body and label[1] in (names if isinstance(names,list) else [names])


def lineage(reference,cuts):
    # Each retained node points to itself. Each new edge node points to
    # both original endpoints, and along the layer column to the worn one.
    supports = [{i} for i in range(len(reference["nodes_m"]))]
    roots = list(range(len(supports)))
    for cut in cuts.values():
        keep = cut["retained_nodes"]
        edges = cut["cut_edges"]
        supports = [supports[i] for i in keep]+[supports[i]|supports[j] for i,j in edges]
        roots = [roots[i] for i in keep]+[
            roots[i if cut["depth_m"][i]>0 else j] for i,j in edges]
    return supports,roots


def components(rows):
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    edges = {}
    pairs = []
    for i,row in enumerate(rows):
        for edge in combinations(sorted(row),2):
            pairs.append((i,edges.setdefault(edge,i)))
    n = len(rows)
    graph = coo_matrix((np.ones(len(pairs)),np.array(pairs).T),shape=(n,n))
    return [str(i) for i in connected_components(graph,directed=False)[1]]


class _NoAxis(ValueError):
    pass


def direction(before,after):
    """Prefer the original area mean, then seek a common open hemisphere."""
    from scipy.optimize import linprog

    before = np.asarray(before)
    normal = np.vstack((before/np.linalg.norm(before,axis=1)[:,None],after))
    axis = before.sum(axis=0)
    length = np.linalg.norm(axis)
    if length and np.min(normal @ (axis/length))>1e-8:
        return (axis/length).tolist(),"mean"
    # Maximize the least outward dot product with a box bound on the
    # direction. Positive margin certifies feasibility, not injectivity.
    n = len(normal)
    result = linprog([0.,0.,0.,-1.],A_ub=np.column_stack((-normal,np.ones(n))),
                     b_ub=np.zeros(n),bounds=[(-1.,1.)]*3+[(0.,None)])
    if not result.success or result.x[3]<=0:
        raise _NoAxis("no resolved common outward wear direction")
    # Remove any arbitrary LP bound along a common tangent.
    span = np.linalg.lstsq(normal,normal @ result.x[:3],rcond=None)[0]
    axis = span/np.linalg.norm(span)
    if not np.min(normal @ axis)>1e-8:
        raise _NoAxis("unresolved grazing wear direction")
    return axis.tolist(),"hemisphere"


def _columns(name,tags,groups,normals,children,parents,new):
    """Keep shared cap ancestry together even when a shell has to open."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components

    axes,methods = {},{}
    before,after = {},{}
    for i,key in enumerate(tags):
        before.setdefault(key,[]).append(i)
    for j,key in enumerate(groups):
        after.setdefault(key,[]).append(j)
    revised = [new[tuple(sorted(t))][3] for t in children]

    def resolve(key,left,right):
        axes[key],methods[key] = direction([normals[i] for i in left],
                                           [revised[j] for j in right])

    for key,left in before.items():
        right = after[key]
        try:
            resolve(key,left,right)
            continue
        except _NoAxis:
            pass
        # A vertex or edge cap may touch several old faces. Never copy it
        # across chart seams or assign it to an arbitrary incident face.
        local = {face:i for i,face in enumerate(left)}
        edges = [(local[parents[j][0]],local[i]) for j in right for i in parents[j]]
        graph = coo_matrix((np.ones(len(edges)),np.array(edges).T),shape=(len(left),)*2)
        labels = connected_components(graph,directed=False)[1]
        islands,caps = {},{}
        for i,label in zip(left,labels):
            tags[i] = f"{key}/{label}"
            islands.setdefault(tags[i],[]).append(i)
        for j in right:
            groups[j] = tags[parents[j][0]]
            caps.setdefault(groups[j],[]).append(j)
        for island,faces in islands.items():
            resolve(island,faces,caps[island])
    return dict(before=tags,after=groups,axes=axes,patch=name,methods=methods)


def follow(reference,rebuilt,surfaces,retreat,old,new,origins=None):
    supports,roots = lineage(reference,retreat["cuts"])
    caps = {c["patch"] for c in retreat["cuts"].values()}
    worn = caps | {k for c in retreat["cuts"].values() for k in c["aliases"]}
    reports = {}
    for name,pair in surfaces.items():
        rows = reference["faces"][name]
        incident = {}
        normals = []
        for i,row in enumerate(rows):
            _,label,_,normal,area = old[tuple(sorted(row))]
            if not accepts(pair,label):
                raise ValueError(f"wrong reference material on {name}")
            normals.append(area*normal)
            for node in row:
                incident.setdefault(node,set()).add(i)
        tags = components(rows)
        children,parents,labels,cells,areas,groups = [],[],[],[],[],[]
        for tri in rebuilt["faces"][name]:
            cell,label,xyz,n,area = new[tuple(sorted(tri))]
            parent = retreat["parent_cells"][cell]
            if (not accepts(pair,label) or label!=[reference["cell_bodies"][parent],
                                                    reference["cell_regions"][parent]]):
                raise ValueError(f"unregistered exposed material on {name}")
            # Caps in edge/vertex stars may have multiple adjacent facets.
            # These are candidates, never attributed as overlap areas.
            nodes = ({roots[k] for k in tri} if name in worn
                     else set.union(*(supports[k] for k in tri)))
            hits = sorted(set.intersection(*(incident.get(k,set()) for k in nodes)))
            if not hits or len({tags[i] for i in hits})!=1:
                raise ValueError(f"missing or ambiguous material lineage on {name}")
            if name not in worn and (len(hits)!=1 or old[tuple(sorted(rows[hits[0]]))][0]!=parent):
                raise ValueError(f"wrong parent cell on {name}")
            key = sorted(tri)
            children.append(key if np.cross(xyz[1]-xyz[0],xyz[2]-xyz[0]) @ n>0 else key[::-1])
            parents.append(hits)
            groups.append(tags[hits[0]])
            labels.append(label[1])
            cells.append(parent)
            areas.append(float(area))
        if {p for group in parents for p in group}!=set(range(len(rows))):
            raise ValueError(f"missing facet on {name}")
        report = dict(pair=pair,triangles=children,area_m2=sum(areas),facet_m2=areas,
                      materials=labels,parent_cells=cells,incident_faces=parents)
        if name in caps:
            from ._partition_radial import kernel,validate
            origin = (origins or {}).get(name)
            if origin is None:
                try:
                    report["columns"] = _columns(name,tags,groups,normals,children,parents,new)
                except _NoAxis:
                    faces = [table[tuple(sorted(t))] for table,patch in ((old,rows),(new,children))
                             for t in patch]
                    origin = kernel([f[2] for f in faces],[f[3] for f in faces])
            if isinstance(origin,dict):
                report["columns"] = dict(patch=name,origin_m=origin,
                    methods=dict.fromkeys(origin["centers_m"],"radial"))
            elif origin is not None:
                for table,patch in ((old,rows),(new,children)):
                    faces = [table[tuple(sorted(t))] for t in patch]
                    validate([f[2] for f in faces],[f[3] for f in faces],origin)
                report["columns"] = dict(patch=name,origin_m=origin,methods={"all":"radial"})
        reports[name] = report
    return reports


def measure(mesh,fields,reports):
    """Exact reference area means of material-side P1 fields after editing."""
    from .partition_surfaces import _exterior
    exterior = _exterior(mesh)
    tables = {}
    for row in reports.values():
        integral = np.zeros(5)
        for tri in row["triangles"]:
            _,(body,material),_,normal,area = exterior[tuple(sorted(tri))]
            key = body,material
            if key not in tables:
                f = fields[body][material]
                values = np.column_stack((f["temperature_K"],f["displacement_m"]))
                tables[key] = dict(zip(f["nodes"],values,strict=True))
            values = np.mean([tables[key][k] for k in tri],axis=0)
            integral += area*np.r_[values,normal @ values[1:]]
        means = integral/row["area_m2"]
        row.update(mean_K=float(means[0]),mean_displacement_m=means[1:4].tolist(),
                   mean_normal_m=float(means[-1]))
