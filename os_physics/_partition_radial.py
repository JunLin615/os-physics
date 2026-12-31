"""Central projection between star-shaped piecewise planar skins."""
import numpy as np

from ._contact_envelope import _split, _area, WEIGHTS


def kernel(triangles,normals):
    """Maximize the clearance to all outward planes in a local bounding box."""
    from scipy.optimize import linprog
    x = np.asarray(triangles)
    n = np.asarray(normals)
    offset = x.min(axis=(0,1))
    size = np.ptp(x,axis=(0,1))
    length = max(size)
    planes = np.einsum("ij,ij->i",(x[:,0]-offset)/length,n)
    result = linprog([0.,0.,0.,-1.],A_ub=np.column_stack((n,np.ones(len(n)))),
                     b_ub=planes,bounds=[(-1.,1.+s/length) for s in size]+[(0.,None)])
    if not result.success or min(planes-n @ result.x[:3])<=1e-8:
        raise ValueError("no resolved common radial wear kernel")
    return (offset+length*result.x[:3]).tolist()


def clips(a,b,origin):
    """Clip on a against b's cone. Return both areas and target barycentrics."""
    # Homogeneous barycentrics avoid projecting across the horizon.
    coeff = np.linalg.solve((b-origin).T,(a-origin).T).T
    poly = np.eye(3)
    for edge in coeff.T:
        poly,_ = _split(poly,edge)
        if poly is None or len(poly)<3:
            return
    for j in range(1,len(poly)-1):
        p = poly[[0,j,j+1]]
        q = np.maximum(p @ coeff,0.)
        if np.any(q.sum(axis=1)<=0):
            raise ValueError("unresolved radial intersection")
        q /= q.sum(axis=1,keepdims=True)
        left,right = abs(np.linalg.det(p)),abs(np.linalg.det(q))
        if max(left,right)>1e-13:
            yield float(left*_area(a)),float(right*_area(b)),q


def validate(triangles,normals,origin):
    for i,(a,n) in enumerate(zip(triangles,normals,strict=True)):
        if (a[0]-origin) @ n <= 1e-8*np.max(abs(a-origin)):
            raise ValueError("radial origin must be inside each outward plane")
        for b in triangles[:i]:
            if sum(u for u,_,_ in clips(a,b,origin))>1e-8*min(_area(a),_area(b)):
                raise ValueError("ambiguous radial history, overlapping directions")


def _pieces(skin,panels):
    if panels is not None:
        for i,face in enumerate(panels):
            for p in face:
                yield i,p @ skin["tri"][i],WEIGHTS
    else:
        for i,t in enumerate(skin["tri"]):
            for k,x in enumerate(t):
                for j in (-1,1):
                    yield i,np.array([x,(x+t[(k+j)%3])/2,t.mean(axis=0)]),[1.]


def overlap(old,new,origin,lanes,left=None,right=None):
    """Keep extensive donor accounting separate from receiver averaging."""
    atlas = isinstance(origin,dict)
    for side,skin in (("before",old),("after",new)):
        if atlas:
            if len(origin[side])!=len(skin["tri"]):
                raise ValueError("radial atlas face count changed")
            for key,center in origin["centers_m"].items():
                ids = [i for i,k in enumerate(origin[side]) if k==key]
                validate(skin["tri"][ids],skin["n"][ids],center)
        else:
            validate(skin["tri"],skin["n"],origin)
    a,b = list(_pieces(old,left)),list(_pieces(new,right))
    width = 6 if left is not None else 1
    def site(i):
        return i*width if left is not None else i//2
    size = site(len(a))
    donors,receivers = [],[]
    used = np.zeros(len(a))
    for j,(face,t,v) in enumerate(b):
        if site(j)==len(donors):
            donors.extend({} for _ in v)
            receivers.extend({} for _ in v)
        center = origin
        if atlas:
            group = origin["after"][face]
            routes = origin.get("exchange",[])
        covered = 0.
        for i,(parent,s,w) in enumerate(a):
            if old["material"][parent]!=new["material"][face]:
                continue
            if atlas:
                source = origin["before"][parent]
                if source!=group and [source,group] not in routes:
                    continue
                center = origin["centers_m"][source]
            for u,r,_ in clips(s,t,center):
                used[i] += u
                covered += r
                for rows,area in ((donors,u),(receivers,r)):
                    for p,weight in enumerate(v):
                        row = rows[site(j)+p]
                        for k,f in enumerate(w):
                            key = site(i)+k
                            row[key] = row.get(key,0.)+float(weight*f*area)
        if covered>(1+1e-8)*_area(t):
            raise ValueError("excess radial receiver coverage")
    if any(u>(1+1e-8)*_area(t) for u,(_,t,_) in zip(used,a)):
        raise ValueError("excess radial donor coverage")
    def expand(rows):
        if left is not None:
            return rows
        return [{k+lane*size:v*f for k,v in row.items()}
                for lane,(f,_) in enumerate(lanes) for row in rows]
    return expand(donors),expand(receivers)


def _partition(rows,old,new,parents):
    """Keep ambiguous cap ancestors together, then join compatible neighbours."""
    from itertools import combinations
    from scipy.cluster.hierarchy import DisjointSet

    components = DisjointSet(range(len(rows)))
    children = [[] for _ in rows]
    for j,hits in enumerate(parents):
        if not hits:
            raise ValueError("missing radial cap ancestry")
        children[hits[0]].append(j)
        for i in hits[1:]:
            components.merge(hits[0],i)

    def fit(group):
        sides = [[old[i] for i in sorted(group)],
                 [new[j] for i in sorted(group) for j in children[i]]]
        faces = sides[0]+sides[1]
        center = kernel([f[2] for f in faces],[f[3] for f in faces])
        for side in sides:
            validate([f[2] for f in side],[f[3] for f in side],center)
        return center

    # Preserve a feasible whole component before trying any cuts.
    from ._partition_facets import components as connected
    tags = connected(rows)
    edges = {}
    for i,row in enumerate(rows):
        for edge in combinations(sorted(row),2):
            edges.setdefault(edge,[]).append(i)
    pairs = sorted((-float(old[i][3] @ old[j][3]),i,j)
                   for incident in edges.values() for i,j in combinations(incident,2))
    for hits in parents:
        if len({tags[i] for i in hits})>1:
            raise ValueError("ambiguous radial cap across components")
    groups = {}
    for i,tag in enumerate(tags):
        groups.setdefault(tag,[]).append(i)
    complete = {}
    for group in groups.values():
        try:
            complete[group[0]] = fit(group)
        except ValueError:
            continue
        for i in group:
            components.merge(group[0],i)
    for _,i,j in pairs:
        if components.connected(i,j):
            continue
        try:
            fit(components.subset(i)|components.subset(j))
        except ValueError:
            continue
        components.merge(i,j)
    labels = [None]*len(rows)
    centers = {}
    for group in components.subsets():
        first = min(group)
        name = str(first)
        centers[name] = complete[first] if first in complete else fit(group)
        for i in group:
            labels[i] = name
    return labels,[labels[p[0]] for p in parents],centers


def _exchange(atlas,tables,routes):
    """Check disjoint cones per donor and disjoint images per receiver."""
    from .overlap import _clip
    if not isinstance(routes,list):
        raise ValueError("list directed radial exchange pairs")
    targets = {k:([k] if k in tables[1] else []) for k in atlas["centers_m"]}
    for pair in routes:
        if (not isinstance(pair,list) or len(pair)!=2
                or not all(isinstance(k,str) for k in pair)
                or pair[0] not in targets or pair[1] not in tables[1]
                or pair[1] in targets[pair[0]]):
            raise ValueError("give distinct directed radial exchange pairs")
        targets[pair[0]].append(pair[1])
    images = {}
    for k,groups in targets.items():
        center = atlas["centers_m"][k]
        faces = [f for g in groups for f in tables[1][g]]
        validate([f[2] for f in faces],[f[3] for f in faces],center)
        for g in groups:
            for j,target in enumerate(tables[1][g]):
                prior = images.setdefault((g,j),[])
                for donor in tables[0][k]:
                    if donor[1]!=target[1]:
                        continue
                    for _,area,q in clips(donor[2],target[2],center):
                        if area<=1e-13*target[4]:
                            continue
                        # Two different donor centers can send the same material
                        # into one part of a face even with low total coverage.
                        for other,tri,size in prior:
                            if k==other:
                                continue
                            ratio = 2*sum(a for a,_ in _clip(q[:,:2],tri))
                            if ratio*target[4]>1e-8*min(area,size):
                                raise ValueError("overlapping radial exchange images")
                        prior.append((k,q[:,:2],area))
    atlas["exchange"] = routes


def _remesh(left,old,new,request,cut_mesh=None):
    """Route old kernels to independently numbered receiver triangles."""
    from .overlap import _array

    limit = float(_array(request["max_travel_m"],(),"max_travel_m"))
    if limit<=0:
        raise ValueError("give positive max_travel_m")
    if "before" in request:
        tags = request["before"]
        supplied = request.get("centers_m",{})
        if not isinstance(supplied,dict) or set(supplied)-set(tags):
            raise ValueError("give centers for donor groups")
    else:
        if "centers_m" in request:
            raise ValueError("name donor groups with centers")
        tags,_,supplied = _partition(left,old,[],[])
        if cut_mesh is not None:
            # For a fan cut, the old opposite node is the actual centre
            # of the material rays. A Chebyshev centre can instead send
            # points past an acute corner onto the back of a neighbour.
            tips = {}
            for k,row,f in zip(tags,left,old,strict=True):
                tip, = set(cut_mesh["tetrahedra"][f[0]])-set(row)
                tips.setdefault(k,set()).add(tip)
            for k,ids in tips.items():
                if len(ids)==1:
                    i, = ids
                    center = np.asarray(cut_mesh["nodes_m"][i])
                    faces = [f for key,f in zip(tags,old) if key==k]
                    try:
                        validate([f[2] for f in faces],[f[3] for f in faces],center)
                    except ValueError:
                        continue
                    supplied[k] = center
    sources = {}
    for key,f in zip(tags,old,strict=True):
        sources.setdefault(key,[]).append(f)
    prefix = "receiver:"
    while any(k.startswith(prefix) for k in sources):
        prefix = "_"+prefix
    names = [prefix+str(i) for i in range(len(new))]
    targets = {k:[f] for k,f in zip(names,new,strict=True)}
    centers,routes,bounds = {},[],[]
    for k,faces in sources.items():
        tri,normals = zip(*[(f[2],f[3]) for f in faces])
        c = (_array(supplied[k],(3,),"radial center") if k in supplied
             else np.asarray(kernel(tri,normals)))
        validate(tri,normals,c)
        centers[k] = c.tolist()
        for name,(_,tag,t,m,size) in zip(names,new,strict=True):
            if (t[0]-c) @ m <= 1e-8*np.max(abs(t-c)):
                continue
            checks = []
            for _,label,a,n,area in faces:
                if tag!=label:
                    continue
                for u,v,q in clips(a,t,c):
                    if max(u,v)<=1e-13*min(area,size):
                        continue
                    # For any target point x on this clipped triangle,
                    # donor = c + r(x)*(x-c). The affine denominator of
                    # r is positive, so its extremes occur at vertices.
                    rays = q @ t-c
                    depth = rays @ n
                    if min(depth)<=0:
                        raise ValueError("unresolved remesh horizon")
                    ratio = ((a[0]-c) @ n)/depth
                    bound = max(abs(1-ratio))*max(np.linalg.norm(rays,axis=1))
                    checks.append((n @ m>0 and bound<=limit,float(bound)))
            if any(ok for ok,_ in checks):
                if not all(ok for ok,_ in checks):
                    raise ValueError("ambiguous remesh route, subdivide donor group")
                routes.append([k,name])
                bounds.append(max(d for _,d in checks))
    atlas = dict(before=tags,after=names,centers_m=centers,travel_bounds_m=bounds,
                 unmatched_after=sorted(set(names)-{dst for _,dst in routes}))
    _exchange(atlas,[sources,targets],routes)
    return atlas


def resolve(reference,rebuilt,name,request,retreat):
    """Bind a radial atlas to this edit's face order, before any gauge clipping."""
    from .partition_surfaces import _exterior
    from ._partition_facets import components,lineage
    from .overlap import _array

    left,right = reference["faces"][name],rebuilt["faces"][name]
    remesh = request.get("partition")=="remesh"
    allowed = {"before","centers_m","partition"}
    allowed.update({"max_travel_m"} if remesh else {"after","exchange"})
    if set(request)-allowed:
        raise ValueError("unknown radial atlas setting")
    before = request.get("before",components(left))
    def labels(side,faces):
        if (not isinstance(side,list) or len(side)!=len(faces)
                or not all(isinstance(k,str) and k.strip() for k in side)
                or len({tuple(sorted(t)) for t in faces})!=len(faces)):
            raise ValueError("give one radial group per distinct face")
    def records(mesh,rows):
        exterior = _exterior(mesh)
        if any(tuple(sorted(t)) not in exterior for t in rows):
            raise ValueError("give exterior remesh faces")
        return [exterior[tuple(sorted(t))] for t in rows]
    labels(before,left)
    if remesh:
        if "max_travel_m" not in request:
            raise ValueError("give max_travel_m for radial remesh")
        if len({tuple(sorted(t)) for t in right})!=len(right):
            raise ValueError("give distinct receiver triangles")
        worn = retreat and any(name in [cut["patch"],*cut["aliases"]]
                               for cut in retreat["cuts"].values())
        return _remesh(left,records(reference,left),records(rebuilt,right),request,
                       reference if worn else None)
    auto = "partition" in request
    if auto and (request["partition"]!="auto" or set(request)&{"before","after","centers_m"}):
        raise ValueError("use partition auto without manual groups or centers")
    after = request.get("after")
    supplied = request.get("centers_m",{})
    if after is None:
        if retreat and any(name in [cut["patch"],*cut["aliases"]]
                           for cut in retreat["cuts"].values()):
            _,roots = lineage(reference,retreat["cuts"])
        elif auto and retreat is None and ({tuple(sorted(t)) for t in left}==
                                            {tuple(sorted(t)) for t in right}):
            roots = range(len(reference["nodes_m"]))
        else:
            raise ValueError("give rebuilt radial groups without wear ancestry")
        incident = {}
        for i,t in enumerate(left):
            for node in t:
                incident.setdefault(node,set()).add(i)
        parents = [sorted(set.intersection(*(incident.get(roots[k],set()) for k in t)))
                   for t in right]
        if auto:
            before,after,supplied = _partition(left,records(reference,left),
                                               records(rebuilt,right),parents)
        else:
            after = []
            for hits in parents:
                tags = {before[i] for i in hits}
                if len(tags)!=1:
                    raise ValueError("ambiguous radial seam, supply explicit after groups")
                after.append(tags.pop())
    labels(after,right)
    if (set(before)!=set(after) or not isinstance(supplied,dict)
            or set(supplied)-set(before)):
        raise ValueError("match radial groups across the edit")
    centers = {}
    tables = []
    for mesh,faces,tags in ((reference,left,before),(rebuilt,right,after)):
        exterior = _exterior(mesh)
        table = {}
        for t,k in zip(faces,tags):
            table.setdefault(k,[]).append(exterior[tuple(sorted(t))])
        tables.append(table)
    for k in tables[0]:
        if k in supplied:
            centers[k] = _array(supplied[k],(3,),"radial center").tolist()
        else:
            faces = tables[0][k]+tables[1][k]
            centers[k] = kernel([f[2] for f in faces],[f[3] for f in faces])
        for table in tables:
            validate([f[2] for f in table[k]],[f[3] for f in table[k]],centers[k])
    atlas = dict(before=before,after=after,centers_m=centers)
    if "exchange" in request:
        _exchange(atlas,tables,request["exchange"])
    return atlas
