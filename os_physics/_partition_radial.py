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
    for skin in (old,new):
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
        covered = 0.
        for i,(parent,s,w) in enumerate(a):
            if old["material"][parent]!=new["material"][face]:
                continue
            for u,r,_ in clips(s,t,origin):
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
