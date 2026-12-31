"""Integrate affine facet envelopes in source barycentric coordinates."""
import numpy as np


def _split(poly, values):
    """Positive and negative convex pieces. Assign exact ties to the first."""
    heights = poly @ values
    if min(heights)>=0:
        return poly,None
    if max(heights)<=0:
        return None,poly
    pos,neg = [],[]
    for i,h in enumerate(heights):
        g = heights[i-1]
        if g<0<h or g>0>h:
            x = poly[i-1]+g/(g-h)*(poly[i]-poly[i-1])
            pos.append(x)
            neg.append(x)
        if h>=0:
            pos.append(poly[i])
        if h<=0:
            neg.append(poly[i])
    return np.asarray(pos),np.asarray(neg)


def _insert(regions, footprint, gap):
    # Subtract the portion covered by a strictly lower admissible plane.
    for poly,old in regions:
        if old is not None:
            keep,poly = _split(poly,gap-old)
            if keep is not None:
                yield keep,old
            if poly is None:
                continue
        for edge in footprint:
            poly,rest = _split(poly,edge)
            if rest is not None:
                yield rest,old
            if poly is None:
                break
        if poly is not None:
            yield poly,gap


def envelope(tri,normal,skins,options,initial):
    regions = [(initial,None)]
    for target in sorted(options):
        law = options[target]
        reach = law["search_m"]
        skin = skins[target]
        candidates = ((skin["lo"]<=tri.max(axis=0)+reach).all(axis=1)
                      & (skin["hi"]>=tri.min(axis=0)-reach).all(axis=1)
                      & (skin["n"] @ normal<0))
        for j in np.flatnonzero(candidates):
            delta = tri-skin["tri"][j,0]
            gap = delta @ skin["n"][j]
            uv = delta @ skin["dual"][j]
            edges = [1-uv.sum(axis=1), *uv.T, reach+gap, reach-gap]
            if any(max(edge)<0 for edge in edges):
                continue
            regions = list(_insert(regions,edges,gap))
    return regions


def _regions(tri,normal,skins,options,initial):
    for poly,gap in envelope(tri,normal,skins,options,initial):
        if gap is None:
            yield poly
        else:
            for part in _split(poly,gap):
                if part is not None:
                    yield part


def _rule():
    # Positive degree-three quadrature, including the collapsed Jacobian.
    u,wu = np.polynomial.legendre.leggauss(3)
    v,wv = np.polynomial.legendre.leggauss(2)
    for a,w in zip((u+1)/2,wu):
        for b,z in zip((v+1)/2,wv):
            yield [a,(1-a)*b,(1-a)*(1-b)], w*z*(1-a)/2


SITES,WEIGHTS = map(np.asarray, zip(*_rule()))
FIT = np.linalg.solve(SITES.T @ (WEIGHTS[:,None]*SITES), SITES.T*WEIGHTS)


def quadrature(tri,normal,skins,options,panels=None,replay=False,cut=None):
    total = 0.
    for parent,start in enumerate(panels if panels is not None else [np.eye(3)]):
        start = np.asarray(start)
        # Subdivide in parent coordinates so even slender panels can evaluate
        # their affine history without inverting the small child triangle.
        regions = [np.eye(3)] if replay else _regions(start @ tri,normal,skins,options,np.eye(3))
        if cut is not None:
            regions = (piece for poly in regions for piece in cut(parent,start,poly))
        for poly in regions:
            for i in range(1,len(poly)-1):
                local = poly[[0,i,i+1]]
                ratio = abs(float(np.linalg.det(local)))
                area = ratio*abs(float(np.linalg.det(start)))
                if not area:
                    continue
                piece = local @ start
                total += area
                for w,weight in zip(SITES,WEIGHTS):
                    yield w @ piece, area*weight, piece, parent, w @ local, ratio
    if not np.isclose(total,1.,atol=0.,rtol=1e-10):
        raise ValueError("unresolved contact envelope coverage")


def remap(state, samples):
    """Subdivide the previous source panels before the tangential return."""
    prior = {tuple(k):v for k,v in state["anchors"]}
    wear = {tuple(k):v for k,v in state.get("wear",[])}
    if len(prior)!=len(state["anchors"]) or len(wear)!=len(state.get("wear",[])):
        raise ValueError("duplicate panel history")
    new = dict(state,anchors=[])
    heat = {tuple(k):v for k,v in state.get("heat",[])}
    for field in ("wear","heat"):
        if field in state:
            new[field] = []
    for s in samples:
        src = [s["source"],s["face"]]
        q = s["quadrature"]
        parent,local,ratio = s.pop("_parent")
        keys = [(*src,parent*6+k) for k in range(6)]
        key = src+[q]
        for field,table in (("wear",wear),("heat",heat)):
            value = table.get(keys[q%6])
            if value is not None:
                new[field].append([key,(np.asarray(value)*ratio).tolist()])
        rows = [prior.get(k) for k in keys]
        if not any(rows):
            continue
        if any(v is None for v in rows) or len({
                (v["face"],v["target"],v["active"],v["time_s"]) for v in rows})!=1:
            raise ValueError("unresolved partner identity within friction panel")
        if ratio==1 and np.array_equal(local,SITES[q%6]):
            anchor = rows[q%6]
        else:
            # Target projection is affine. Project the nonlinear elastic
            # extension in weighted L2, then return to Coulomb in apply().
            anchor = dict(rows[0])
            for field in ("shape","elastic_m"):
                anchor[field] = (local @ FIT @ np.array([v[field] for v in rows])).tolist()
        new["anchors"].append([key,anchor])
    return new


def overlap(old,new,left,right):
    """Reference intersections of material panels, distributed to their sites."""
    from .overlap import _clip
    from .follower_friction import _axes

    def pieces(skin,panels):
        for i,face in enumerate(panels):
            for triangle in face:
                yield i,triangle @ skin["tri"][i]

    donors = list(pieces(old,left))
    used = np.zeros(len(donors))
    rows = []
    for j,b in pieces(new,right):
        axes = _axes(new,j)
        target = (b-b[0]) @ axes.T
        row = {}
        for k,(i,a) in enumerate(donors):
            if (old["material"][i]!=new["material"][j]
                    or old["n"][i] @ new["n"][j]<1-1e-10
                    or max(abs((a-b[0]) @ new["n"][j]))>1e-10):
                continue
            area = sum(x for x,_ in _clip((a-b[0]) @ axes.T,target))
            if area:
                used[k] += area
                for t,w in enumerate(WEIGHTS):
                    row[6*k+t] = float(area*w)
        if sum(row.values()) > (1+1e-8)*_area(b):
            raise ValueError("excess receiver panel coverage")
        rows.extend({k:v*float(w) for k,v in row.items()} for w in WEIGHTS)
    if any(x>(1+1e-8)*_area(a) for x,(_,a) in zip(used,donors)):
        raise ValueError("excess donor panel coverage")
    return rows


def _area(a):
    return .5*np.linalg.norm(np.cross(a[1]-a[0],a[2]-a[0]))


def carry_wear(source,skin,a,b,rows,wear,state):
    def key(s):
        return source,s["face"],s["quadrature"]
    values = np.array([wear.pop(key(s),[0.,0.]) for s in a])
    if not np.isfinite(values).all() or np.any(values<0):
        raise ValueError("invalid panel wear")
    full = [skin["area"][s["face"]]*s["fraction"] for s in a]
    carried = np.zeros((len(b),2))
    for j,row in enumerate(rows):
        for i,area in row.items():
            carried[j] += values[i]*(area/full[i])
        if carried[j].any():
            state["wear"].append([list(key(b[j])),carried[j].tolist()])
    before,after = values.sum(axis=0),carried.sum(axis=0)
    return {k:dict(slip_J=float(v[0]),wear_m3=float(v[1]))
            for k,v in (("before",before),("retained",after),("removed",before-after))}
