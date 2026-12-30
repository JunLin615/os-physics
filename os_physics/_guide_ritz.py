"""Tensor Legendre trial space for a guided rectangular coupon."""
from dataclasses import dataclass
from functools import reduce

import numpy as np
from numpy.polynomial import legendre
from scipy.linalg import cho_factor, cho_solve


@dataclass(frozen=True)
class Model:
    length: float
    width: float
    modulus: float
    stiffness: float
    nx: float
    ny: float
    peak: float
    fall: float
    nu: float = 0.
    gy: float = 0.
    gz: float = 0.
    guide_min: float | None = None

    def free_gradient(self, y, z):
        """Normal projection of the compatible lift at normalized end coordinates."""
        return self.nx*self.length*self.width*(self.gy*(y-.5)+self.gz*(z-.5))

    @property
    def shear(self):
        return self.modulus/(2*(1+self.nu))

    @property
    def lame_first(self):
        return self.modulus*self.nu/((1+self.nu)*(1-2*self.nu))


def basis(x, p):
    """Endpoint functions and interior bubbles on [-1,1]."""
    coeff = np.eye(p+1)
    coeff[:2, :2] = [[.5, .5], [-.5, .5]]
    for j in range(2, p+1):
        coeff[j-2, j] = -1.
    values = legendre.legvander(x, p)
    return values @ coeff, values[:, :-1] @ legendre.legder(coeff)


def elasticity(p, model):
    """Unconstrained tensor stiffness and component index arrays."""
    L, W = model.length, model.width
    x, w = legendre.leggauss(p+1)
    shape, gradient = basis(x, p)
    lines = [(shape, 2/h*gradient, w*h/2) for h in (L, W, W)]

    def gram(i, j):
        return reduce(np.kron, (line[int(axis == i)].T @ (line[2][:, None]*line[int(axis == j)])
                                for axis, line in enumerate(lines)))

    # mu*(grad v:grad u + grad v:grad u.T) + lambda*div v*div u.
    g = [[gram(i, j) for j in range(3)] for i in range(3)]
    laplace = sum(g[i][i] for i in range(3))
    mu, lam = model.shear, model.lame_first
    bulk = np.block([[mu*(g[j][i]+(laplace if i == j else 0.))+lam*g[i][j]
                      for j in range(3)] for i in range(3)])
    return bulk, np.arange(len(bulk)).reshape((3, p+1, p+1, p+1))


def responses(p, skew_m, model, *, volume=False):
    """Free axial trace under guide motion and unit axial trace test loads."""
    L = model.length
    bulk, (ix, iy, iz) = elasticity(p, model)
    fixed = np.concatenate([ix[0].ravel(), iy[1].ravel(), iz[:, :, 0].ravel()])
    free = np.setdiff1d(np.arange(len(bulk)), fixed)
    u = np.zeros(len(bulk))
    u[iy[1, :2, :2]] = np.array([-.5, .5])*skew_m
    if model.gz:
        # Removing the compatible thermal lift leaves +gz*x²/2 at z=0.
        # On [-1,1], (x/L)² = (1+s)/2 + (P2(s)-1)/6.
        if p < 2:
            raise ValueError("quadratic displacement required for the bottom correction")
        u[iz[1, :2, 0]] = .5*model.gz*L**2
        u[iz[2, :2, 0]] = model.gz*L**2/12
    right = ix[1].ravel()
    rhs = np.zeros((len(bulk), len(right)+1))
    rhs[:, 0] = -bulk @ u
    rhs[right, np.arange(len(right))+1] = 1.
    solution = cho_solve(cho_factor(bulk[np.ix_(free, free)]), rhs[free])
    if volume:
        coefficients = np.zeros_like(rhs)
        coefficients[free] = solution
        coefficients[:, 0] += u
        return coefficients, right
    return solution[np.searchsorted(free, right)]
