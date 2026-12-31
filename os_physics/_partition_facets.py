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


def follow(reference,rebuilt,surfaces,retreat,old,new):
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
            axes = {}
            for key in sorted(set(tags)):
                direction = np.sum([n for n,t in zip(normals,tags) if t==key],axis=0)
                length = np.linalg.norm(direction)
                if not length:
                    raise ValueError(f"ambiguous wear direction on {name}")
                axes[key] = (direction/length).tolist()
            report["columns"] = dict(before=tags,after=groups,axes=axes,patch=name)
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
