"""Self-balanced upper-face sensor tractions for supported thermal bow."""
import numpy as np
from numpy.polynomial import legendre, Legendre

from ._guide_stress import metric
from .stop_motion import _table


def geometry(spec,W):
    # Horizontal distance from the central to either outer patch, then
    # full rectangular widths in x and y. Centers lie on the midline.
    a,b,c = _table(spec,(3,),"patches_m")/W
    if min(a,b,c)<=0 or a+b/2>.5 or c>1:
        raise ValueError("patches_m needs positive half span and x,y widths fitting the top")
    centers = .5+a*np.arange(-1,2)
    if np.any(np.diff(centers)<=0) or np.any(centers-b/2>=centers+b/2) or .5-c/2>=.5+c/2:
        raise ValueError("patch geometry is unresolved at floating point precision")
    return a,b,c


def _axis(x,w,limits):
    edges = np.unique(np.clip(np.r_[0.,limits,1.],0.,1.))
    lengths = np.diff(edges)
    q = (edges[:-1,None]+lengths[:,None]*(1+x)/2).ravel()
    weights = (lengths[:,None]*w).ravel()
    # The weighted evaluation map has orthonormal columns.
    interp = legendre.legvander(2*q-1,len(x)-1) @ np.linalg.inv(legendre.legvander(x,len(x)-1))
    return q,weights,np.sqrt(weights[:,None]/w)*interp


def _shape(q,a,b):
    g,f,j = np.zeros((3,len(q)))
    for center,scale in ((.5-a,-1.),(.5,2.),(.5+a,-1.)):
        left = q-(center-b/2)
        length = np.clip(left,0.,b)
        g += scale*((left>0)&(left<b))
        f += scale*length
        j += scale*length*(left-length/2)
    return np.array([g,f,j])/(a*b)


def _depth(x,h,p):
    # First shape transfers the prescribed load, others have zero
    # traction at both ends. Use Legendre algebra on [-1,1].
    t = Legendre([.5,.5])
    shapes = [t**2*(3-2*t)]+[t**2*(1-t)**2*Legendre.basis(k) for k in range(p-2)]
    return np.array([[v.deriv(i)(x)*(2/h)**i for v in shapes] for i in range(3)]).transpose(0,2,1)


def _stress(values,depth):
    g,f,j = values
    v,d,dd = depth
    out = np.zeros((6,len(g),*v.shape))
    out[2] = g[:,None,None]*v
    out[4] = -f[:,None,None]*d
    out[0] = j[:,None,None]*dd
    return out


def columns(x,w,h,nu,patches):
    """Gauss volume coordinates followed by an orthogonal tail factor."""
    a,b,c = patches
    cuts = [.5+i*a+s*b/2 for i in (-1,0,1) for s in (-1,1)]
    q,wx,mx = _axis(x,w,cuts)
    y,wy,my = _axis(x,w,[.5-c/2,.5+c/2])
    profile = (abs(y-.5)<c/2)/c
    depth = _depth(x,h,len(x)-2)
    stress = metric(_stress(_shape(q,a,b),depth),nu)
    weight = h*np.array([1,1,1,2,2,2])[:,None,None]*wx[:,None]*w
    stress *= np.sqrt(weight)[:,:,:,None]
    profile *= np.sqrt(wy)
    # First take the y projection, then x. The two residuals are
    # orthogonal, retaining all stress cross terms between depth modes.
    py = my.T @ profile
    ey = np.linalg.norm(profile-my @ py)
    px = np.einsum("ij,kilm->kjlm",mx,stress)
    ex = stress-np.einsum("ij,kjlm->kilm",mx,px)
    count = depth.shape[-1]
    tail = np.vstack([ey*stress.reshape(-1,count),np.linalg.norm(py)*ex.reshape(-1,count)])
    coeff = px[:,:,None,:,:]*py[:,None,None]
    return coeff.reshape(-1,count),np.linalg.qr(tail,mode="r")
