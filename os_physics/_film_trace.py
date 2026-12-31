"""Bonded plane-stress film on horizontal triangular solid traces."""
from collections import Counter
from itertools import combinations

import numpy as np

from . import _sparse


def _operator(x,face,w,edges):
    spans = x[face[1:],:2]-x[face[0],:2]
    grad = np.array([[-1,-1],[1,0],[0,1]]) @ np.linalg.inv(spans).T
    nodes = list(face)
    if edges:
        mid = []
        for i,j in combinations(range(3),2):
            nodes.append(edges[tuple(sorted((face[i],face[j])))])
            mid.append(4*(w[i]*grad[j]+w[j]*grad[i]))
        grad = np.vstack(((4*w[:,None]-1)*grad,mid))
    B = np.zeros((3,2*len(nodes)))
    B[0,::2],B[1,1::2] = grad.T
    B[2,::2],B[2,1::2] = grad.T[::-1]
    return (3*np.array(nodes)[:,None]+[0,1]).ravel(),B


def curvature(grad):
    """Engineering bending strain per metre of signed offset, P2 transverse displacement."""
    H = [4*np.outer(g,g) for g in grad]
    H.extend(4*(np.outer(a,b)+np.outer(b,a)) for a,b in combinations(grad,2))
    return -np.array([[a[0,0],a[1,1],2*a[0,1]] for a in H]).T


def readings(x,mapping,result):
    edges = {tuple(e):i for i,e in enumerate(result.get("mid_edges",[]),len(x))}
    u = np.array(result["displacement_m"]+result.get("mid_displacement_m",[])).ravel()
    for face,w in mapping:
        ids,B = _operator(x,face,w,edges)
        yield B @ u[ids]


def stiffness(x,cells,edges,size,*,triangles,thickness_m,E_Pa,nu,source,offset_m=None):
    faces = np.asarray(triangles)
    exterior = Counter(tuple(sorted(f)) for c in cells for f in combinations(c,3))
    if (not isinstance(source,str) or not source.strip() or faces.ndim!=2 or
            faces.shape[1]!=3 or not len(faces) or faces.dtype.kind not in "iu" or
            any(exterior[tuple(sorted(f))]!=1 for f in faces) or
            len(set(map(tuple,np.sort(faces))))!=len(faces) or
            np.any(np.ptp(x[faces,2],axis=1)>1e-12)):
        raise ValueError("use sourced film data on unique horizontal exterior triangles")
    h,E,v = [np.broadcast_to(np.asarray(a,float),(len(faces),)) for a in (thickness_m,E_Pa,nu)]
    if not np.isfinite([h,E,v]).all() or min(h)<=0 or min(E)<=0 or min(v)<=-1 or max(v)>=.5:
        raise ValueError("check thickness, Young modulus and Poisson ratio")
    edge_ids = {tuple(e):i for i,e in enumerate(edges or (),len(x))}
    if offset_m is not None and (not edge_ids or not np.isfinite(float(offset_m))):
        raise ValueError("eccentric film needs a P2 solid and finite signed offset")
    indices,blocks = [],[]
    for f,t,m,p in zip(faces,h,E,v):
        area = abs(np.linalg.det(x[f[1:],:2]-x[f[0],:2]))/2
        D = m/(1-p*p)*np.array([[1,p,0],[p,1,0],[0,0,(1-p)/2]])
        block = 0.
        for w in np.eye(3)*.5+1/6:
            ids,B = _operator(x,f,w,edge_ids)
            if offset_m is not None:
                spans = x[f[1:],:2]-x[f[0],:2]
                grad = np.array([[-1,-1],[1,0],[0,1]]) @ np.linalg.inv(spans).T
                C = curvature(grad)
                ids = np.r_[ids,ids[::2]+2]
                B = np.column_stack([B,offset_m*C])
                # Exact thickness integral about the centroid.
                C = np.pad(C,((0,0),(12,0)))
                block += area*t**3/36*(C.T @ D @ C)
            block += area*t/3*(B.T @ D @ B)
        indices.append(ids)
        blocks.append(block)
    return _sparse.matrix(indices,blocks,size)
