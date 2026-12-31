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


def stiffness(x,cells,edges,size,*,triangles,thickness_m,E_Pa,nu,source,offset_m=None,slope_penalty=None):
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
    K = _sparse.matrix(indices,blocks,size)
    if slope_penalty is not None:
        K += _edge_stiffness(x,faces,edge_ids,size,h,E,v,offset_m,slope_penalty)
    return K


def _seams(x,faces,edges):
    """Interior edge Gauss points, independent of face orientation."""
    adjacency = {}
    for i,face in enumerate(faces):
        for edge in combinations(face,2):
            adjacency.setdefault(tuple(sorted(edge)),[]).append(i)
    for (a,b),pair in adjacency.items():
        if len(pair)==1:
            continue
        if len(pair)!=2:
            raise ValueError("nonmanifold film edge")
        tangent = x[b,:2]-x[a,:2]
        length = np.linalg.norm(tangent)
        normal = np.array([-tangent[1],tangent[0]])/length
        nn = np.array([normal[0]**2,normal[1]**2,2*normal[0]*normal[1]])
        for t in (.5-.5/np.sqrt(3),.5+.5/np.sqrt(3)):
            sides = []
            for i in pair:
                f = faces[i]
                w = (1-t)*(f==a)+t*(f==b)
                spans = x[f[1:],:2]-x[f[0],:2]
                grad = np.array([[-1,-1],[1,0],[0,1]]) @ np.linalg.inv(spans).T
                height = (x[f[(f!=a)&(f!=b)][0],:2]-x[a,:2]) @ normal
                ids,B = _operator(x,f,w,edges)
                slope = -np.sign(height)*(normal @ np.array([B[0,::2],B[1,1::2]]))
                sides.append((i,w,ids,B,curvature(grad),slope,height))
            if sides[0][-1]*sides[1][-1]>=0:
                raise ValueError("overlapping film across a seam")
            yield (a,b),length/2,nn,sides


def _edge_stiffness(x,faces,edges,size,h,E,v,z,penalty):
    if (z is None or type(penalty) not in (float,int) or not 0<penalty<np.inf):
        raise ValueError("positive slope penalty requires eccentric P2 film")
    indices,blocks = [],[]
    for _,weight,nn,sides in _seams(x,faces,edges):
        dofs,moments,jumps = [],[],[]
        scale = 0.
        for i,_,ids,B,C,slope,height in sides:
            t,m,p = h[i],E[i],v[i]
            D = m/(1-p*p)*np.array([[1,p,0],[p,1,0],[0,0,(1-p)/2]])
            inertia = t*(z*z+t*t/12)
            scale = max(scale,inertia*m/(1-p*p)/abs(height))
            dofs.extend([ids,ids[::2]+2])
            moments.extend([t*z*(nn@D@B),inertia*(nn@D@C)])
            jumps.extend([np.zeros(len(ids)),slope])
        # Curvature is -Hess(w), hence the positive consistency terms.
        moment = np.concatenate(moments)/2
        jump = np.concatenate(jumps)
        term = np.outer(jump,moment)
        indices.append(np.concatenate(dofs))
        blocks.append(weight*(term+term.T+penalty*scale*np.outer(jump,jump)))
    return _sparse.matrix(indices,blocks,size) if blocks else 0


def seam_loads(x,faces,mid,loads,h,z,stress,slope,temperature):
    """Move the prescribed average edge moment to the right hand side."""
    edges = {e:i for i,e in enumerate(mid,len(x))}
    force = np.zeros(len(x)+len(edges))
    for _,weight,nn,sides in _seams(x,faces,edges):
        mean = sum(h[i]*z*(nn@(stress[i]+slope[i]*(w@temperature[faces[i]])))/2
                   for i,w,*_ in sides)
        for _,_,ids,_,_,jump,_ in sides:
            force[ids[::2]//3] -= weight*mean*jump
    loads[:,2] += force[:len(x)]
    for e,i in edges.items():
        mid[e][2] += force[i]


def seam_report(x,faces,result):
    edges = {tuple(e):i for i,e in enumerate(result["mid_edges"],len(x))}
    uz = np.asarray(result["displacement_m"]+result["mid_displacement_m"])[:,2]
    length = squared = 0.
    count = 0
    for _,weight,_,sides in _seams(x,faces,edges):
        jump = sum(slope@uz[ids[::2]//3] for _,_,ids,_,_,slope,_ in sides)
        squared += weight*jump**2
        length += weight
        count += 1
    return dict(edges=count//2,length_m=float(length),
                rms_slope_jump=float(np.sqrt(squared/length)) if length else None)


def film_fields(x,faces,mapping,result,temperature,*,thickness_m,stress_Pa,elastic,
                offset_m=None,slope_Pa_K=(0.,0.,0.),slope_penalty=None):
    """One-sided limiting stresses at the two film skins in pixel order."""
    n = len(faces)
    index = {tuple(f):i for i,f in enumerate(faces)}
    h,E,nu = [np.broadcast_to(np.asarray(a,float),(n,)) for a in
              (thickness_m,elastic["E_Pa"],elastic["nu"])]
    stress,slope = [np.broadcast_to(np.asarray(a,float),(n,3)) for a in (stress_Pa,slope_Pa_K)]
    edges = {tuple(e):i for i,e in enumerate(result.get("mid_edges",[]),len(x))}
    u = np.asarray(result["displacement_m"]+result.get("mid_displacement_m",[])).ravel()
    for f,w in mapping:
        i = index[tuple(f)]
        ids,B = _operator(x,f,w,edges)
        strain = B@u[ids]
        bend = np.zeros(3)
        if offset_m is not None:
            spans = x[f[1:],:2]-x[f[0],:2]
            grad = np.array([[-1,-1],[1,0],[0,1]]) @ np.linalg.inv(spans).T
            bend = curvature(grad)@u[ids[::2]+2]
        p = nu[i]
        D = E[i]/(1-p*p)*np.array([[1,p,0],[p,1,0],[0,0,(1-p)/2]])
        imposed = stress[i]+slope[i]*(w@temperature[f])
        centre = strain+(offset_m or 0.)*bend
        yield i,centre,imposed+D@(centre-h[i]*bend/2),imposed+D@(centre+h[i]*bend/2)
