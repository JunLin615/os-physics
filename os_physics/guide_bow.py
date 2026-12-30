"""Complementary-work bounds on the thermal bow of a supported square."""
import numpy as np
from numpy.polynomial import legendre
from scipy.linalg import lstsq

from ._guide_stress import _line, metric, tensor
from .stop_guide import _number
from .stop_motion import _table


def _modes(x,p,h):
    """Legendre columns, derivatives and integrals to the right endpoint."""
    eye = np.eye(p+1)
    v = legendre.legvander(x,p+1)
    primitive = legendre.legint(eye)
    return (v[:,:-1], (2/h)*(v[:,:-2] @ legendre.legder(eye)),
            (h/2)*(primitive.sum(axis=0)-v @ primitive))


def _static(x,p,h,shear):
    # Use in-plane reflection parity. Odd shear bubbles vanish on both
    # sides and have zero integral, allowing free lateral tractions.
    b,db,ib = [v[:,3::2] for v in _line(x,1.,p)]
    a = _modes(x,p,1.)[0][:,::2]
    z = _modes(x,p,h)[0]
    v,dv,iv = _line(x,h,p)
    for m,length in ((v,1.),(dv,0.),(iv,h*(1-x)/2)):
        m[:,0] = length-m[:,1]
    keep = np.r_[shear>0,np.ones(p-1,dtype=bool)]
    v,dv,iv = [m[:,keep] for m in (v,dv,iv)]

    def block(entries):
        first = next(iter(entries.values()))
        return np.stack([entries.get(k,np.zeros_like(first)) for k in range(6)])
    yield block({0:tensor(ib,db,z),1:tensor(db,ib,z),3:tensor(b,b,z)})
    yield block({0:tensor(ib,a,dv),2:tensor(db,a,iv),4:tensor(b,a,v)})
    yield block({1:tensor(a,ib,dv),2:tensor(a,db,iv),5:tensor(a,b,v)})
    yield block({2:tensor(a,a,z[:,:1])})


def _kinematic(x,p,h):
    """Generate symmetric strains and displacements, no rigid rotations."""
    a,b = _modes(x,p,1.)[:2]
    z,dz = _modes(x,p,h)[:2]
    for i in range(3):
        shapes = [(a[:,int(i==k)::2],b[:,int(i==k)::2]) for k in range(2)]+[(z,dz)]
        value = tensor(*(v[0] for v in shapes))
        u = np.zeros((3,*value.shape))
        strain = np.zeros((6,*value.shape))
        u[i] = value
        for j in range(3):
            deriv = tensor(*(v[int(k==j)] for k,v in enumerate(shapes)))
            if j==i:
                strain[i] = deriv
            else:
                strain[2+i+j] = deriv/2
        yield strain,u


def _project(matrix,rhs):
    matrix /= np.linalg.norm(matrix,axis=0)
    coef,_,rank,_ = lstsq(matrix,rhs,lapack_driver="gelsy")
    if rank!=matrix.shape[1]:
        raise ArithmeticError("rank loss in polynomial bow basis")
    return matrix @ coef


def _fields(p,h,nu,normal,shear,thermal):
    x,w = legendre.leggauss(p+2)
    n = len(x)
    w /= 2
    scale = np.sqrt(np.outer([1,1,1,2,2,2],h*tensor(w,w,w)))[:,:,None]
    face = np.sqrt(tensor(w,w))
    trace = legendre.legvander([-1.,1.],p+1) @ np.linalg.inv(legendre.legvander(x,p+1))
    springs = np.sqrt(np.stack([shear,shear,normal]))[:,:,None,None]

    def ends(values):
        a = values.reshape(3,n*n,n,-1)
        return np.einsum("ij,kljm->kilm",trace,a)*face[None,None,:,None]

    def vector(volume,surface):
        return np.vstack([v.reshape(-1,v.shape[-1]) for v in (volume,surface)])

    # Both right sides are represented by work against compatible modes.
    eigen = np.zeros((6,n**3,2))
    eigen[:3,:,0] = np.tile(thermal[0]+(thermal[1]-thermal[0])*(x+1)/2,n*n)
    traction = np.zeros((3,2,n*n,2))
    traction[2,1,:,1] = -30*np.repeat((3*x*x-1)/2,n)
    rhs = vector(scale*metric(eigen,nu,inverse=True),face[None,None,:,None]*traction/
                 np.where(springs>0,springs,1.))
    modes = np.hstack([vector(scale*metric(e,nu,inverse=True),springs*ends(u))
                       for e,u in _kinematic(x,p,h)])
    trial = _project(modes,rhs)
    del modes

    def equilibrium(stress):
        # Foundation reactions in the generalized stress oppose sigma.n.
        reaction = ends(stress[[4,5,2]])*np.array([1.,-1.])[None,:,None,None]
        return vector(scale*metric(stress,nu),
                      np.divide(reaction,springs,out=np.zeros_like(reaction),where=springs>0))
    static = np.hstack([equilibrium(s) for s in _static(x,p,h,shear)])
    defect = rhs+_project(static,trial-rhs)-trial
    return rhs,trial,defect


def solve(width_m,thickness_m,E_Pa,nu,alpha_per_K,delta_K,normal_N_m3,tangent_N_m3,*,degree=4):
    """Bound a P2-weighted mean of the upper face's normal displacement."""
    if not all(_number(v) and v>0 for v in (width_m,thickness_m,E_Pa)):
        raise ValueError("positive width, thickness and Young modulus required")
    if not _number(nu) or not -1<nu<.5 or not _number(alpha_per_K):
        raise ValueError("isotropic stable Poisson ratio and finite CTE required")
    if type(degree) is not int or degree<3:
        raise ValueError("integer degree at least three required")
    normal = _table(normal_N_m3,(2,),"normal_N_m3")
    if np.any(normal<=0):
        raise ValueError("positive normal springs on both faces required")
    shear = _table(tangent_N_m3,(2,),"tangent_N_m3",True)
    thermal = alpha_per_K*_table(delta_K,(2,),"delta_K")
    scale = width_m/E_Pa
    rhs,u,r = _fields(degree,thickness_m/width_m,nu,normal*scale,shear*scale,thermal)
    direct = rhs[:,1] @ u[:,0]
    center = direct+(rhs[:,0]-u[:,0]) @ u[:,1]+.5*(r[:,0] @ r[:,1])
    gaps = np.linalg.norm(r,axis=0)
    radius = .5*gaps[0]*gaps[1]
    return dict(degree=degree,trial_rad=float(direct),center_rad=float(center),
                radius_rad=float(radius),bow_rad=[float(center-radius),float(center+radius)],
                thermal_gap_J=float(gaps[0]**2*E_Pa*width_m**3),
                observation_gap_per_J=float(gaps[1]**2/(E_Pa*width_m**3)))
