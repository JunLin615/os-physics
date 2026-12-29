"""Free mirror. Global Legendre Ritz displacement, continuous thermal series."""
import json
from itertools import product

import numpy as np
from numpy.polynomial.legendre import Legendre, leggauss
from scipy.linalg import solve as linear_solve
from os_physics import mirror, solve

if __package__:
    from .cycle_ramp import load, exact, discrete
else:
    from cycle_ramp import load, exact, discrete


def ritz(degree, temperature, nq=64, intervals=1):
    c = load()
    lengths = np.array(c["parts"]["mirror"]["size_m"])
    m = c["materials"]["A"]
    nu = m["nu"]
    # Normalize by twice the shear modulus.
    lam = nu/(1-2*nu)
    q,w = leggauss(nq)
    q = ((q+1+2*np.arange(intervals)[:,None])/intervals-1).ravel()
    w = np.tile(w,intervals)/(2*intervals)
    d = temperature((q+1)/2)-c["thermal"]["reference_K"]
    axes = np.array(m["principal_expansion"]["axes"])
    principal = (d[:,None]*m["principal_expansion"]["alpha_per_K"]
                 + .5*d[:,None]**2*m["alpha_law"]["slope_per_K2"])
    stress = np.einsum("ai,qa,aj->ijq",axes,principal,axes)
    stress += lam*np.eye(3)[:,:,None]*principal.sum(axis=1)

    ids = np.array([i for i in product(range(degree+1),repeat=3) if 0 < sum(i) <= degree])
    n = len(ids)
    poly = [Legendre.basis(i) for i in range(degree+1)]
    p = np.array([a(q) for a in poly])
    dp = np.array([a.deriv()(q) for a in poly])
    # Derivatives of tensor products. All volume integrals separate.
    blocks = {}
    f = np.zeros((3,n))
    for j in range(3):
        for k in range(3):
            gram = np.ones((n,n))
            for axis,indices in enumerate(ids.T):
                a = dp*2/lengths[axis] if axis == j else p
                b = dp*2/lengths[axis] if axis == k else p
                gram *= ((a*w) @ b.T)[np.ix_(indices,indices)]
            blocks[j,k] = gram
        force = stress[:,j] * w
        for axis,indices in enumerate(ids.T):
            a = dp*2/lengths[axis] if axis == j else p
            if axis == 0:
                force = force @ a[indices].T
            else:
                force *= (a @ w)[indices]
        f += force

    laplace = sum(blocks[i,i] for i in range(3))
    K = np.block([[lam*blocks[i,j]+.5*blocks[j,i]+(.5*laplace if i == j else 0)
                   for j in range(3)] for i in range(3)])
    # Drop three rotational modes by fixing the linear y(x), z(x), z(y)
    # coefficients. Restore the physical corner datum after solving.
    keep = np.ones_like(f,dtype=bool)
    for i,j in ((1,0),(2,0),(2,1)):
        keep[i,(ids[:,j]==1)&(ids.sum(axis=1)==1)] = False
    u = np.zeros_like(f)
    u[keep] = linear_solve(K[np.ix_(keep.ravel(),keep.ravel())],f[keep],assume_a="pos")
    turn = u[1] @ ((1.-(-1.)**ids[:,0])*(-1.)**ids[:,1:].sum(axis=1))/lengths[0]
    # Only the y-linear, z-constant trace contributes to the face slope.
    slope = 2*u[0,(ids[:,1]==1)&(ids[:,2]==0)].sum()/lengths[1]
    return float(-2e6*(slope+turn))


def tetra(n, mode):
    c = load()
    c["parts"]["mirror"]["shape"] = [2*n,n,n]
    r = solve(c)
    model = r["case"]
    s = model["structure"]
    x = np.array(s["nodes_m"])
    fraction = x[:,0]/x[:,0].max()
    t = exact(mode,fraction=fraction)
    grid = np.linspace(0,1,2*n+1)
    samples = exact(mode,fraction=grid)
    interpolated = ritz(12,lambda q: np.interp(q,grid,samples),nq=14,intervals=2*n)
    solution = solve(dict(s,kind="solid",delta_K=(t-model["reference_K"]).tolist()))
    face = mirror.evaluate(x,r["anchors"]["end"]["triangles"],solution,"x+",5e-7)
    return dict(n=n, interpolated_y_ppm=interpolated, sampled_y_ppm=1e6*face["path_gradient"][1],
                coupled_y_ppm=discrete(r,mode)[1])


if __name__ == "__main__":
    for mode in ("step","ramp"):
        for degree in (2,4,6,8,10,12):
            print(json.dumps(dict(mode=mode,degree=degree,
                                  ritz_y_ppm=ritz(degree,lambda x: exact(mode,fraction=x)))))
        for n in (1,2,3,4):
            print(json.dumps(dict(mode=mode,**tetra(n,mode))))
