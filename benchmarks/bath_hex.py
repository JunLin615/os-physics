"""Independent optional Q2 comparison for differential top-face rotation."""
import argparse
import json

import numpy as np
import skfem as sk
from skfem.helpers import div
from skfem.models.elasticity import lame_parameters, linear_elasticity

if __package__:
    from .bath_bow import model
else:
    from bath_bow import model

from os_physics import solve


def hexahedra(n, layers, shear, rise_K=(43/7, 19/7)):
    # Unit cube, displacement normalized by 1 mm and stress by E.
    xy = np.linspace(0., 1., n+1)
    mesh = sk.MeshHex.init_tensor(xy, xy, np.linspace(0., 1., layers+1))
    basis = sk.Basis(mesh, sk.ElementVector(sk.ElementHex2()), intorder=4)
    lam, mu = lame_parameters(1., .25)
    K = sk.asm(linear_elasticity(lam, mu), basis)

    @sk.LinearForm
    def load(v, w):
        # Prescribed lower and upper rises with linear conduction between.
        rise = rise_K[0] + (rise_K[1]-rise_K[0])*w.x[2]
        return (3*lam+2*mu)*2e-5*rise*div(v)

    @sk.BilinearForm
    def springs(u, v, w):
        return (w.kt*(u[0]*v[0]+u[1]*v[1])+w.kn*u[2]*v[2])*.001/70e9

    for z, kn, kt in [(0.,2e12,shear), (1.,5e12,2e12)]:
        facets = mesh.facets_satisfying(lambda x: np.isclose(x[2], z), boundaries_only=True)
        face = sk.FacetBasis(mesh, basis.elem, facets=facets, intorder=4)
        K = K + sk.asm(springs, face, kn=kn, kt=kt)
    u = sk.solve(K, sk.asm(load, basis))
    samples = np.array([np.linspace(0.,1.,5), [.5]*5, [1.]*5])
    return (basis.probes(samples) @ u).reshape(3,5)[2]


def compare(n, layers, shear):
    if n < 4 or n % 4 or layers < 2 or layers % 2:
        raise ValueError("use a positive multiple of four in plane and positive even layers")
    if not 0 <= shear < np.inf:
        raise ValueError("use finite nonnegative lower shear")
    case = model(n, layers, 2, shear)
    result = solve(case)
    nodes = np.array(case["nodes_m"])
    rows = [np.flatnonzero(np.all(np.isclose(nodes, [x,.0005,.001], atol=1e-14, rtol=0),
                                  axis=1)).item() for x in np.linspace(0,.001,5)]
    tet = np.array(result["displacement_m"])[rows,2]/.001
    hexa = hexahedra(n, layers, shear)
    out = []
    for offset, half in [(0,.5),(1,.25)]:
        angles = {}
        for label, values in [("tet",tet), ("hex",hexa)]:
            left = (values[offset]-values[2])/half
            right = (values[2]-values[4-offset])/half
            angles[label] = dict(delta_y_rad=float(right-left), common_y_rad=float((left+right)/2))
        out.append(dict(span_m=2*half*.001, **angles))
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=4)
    parser.add_argument("--layers", type=int, default=4)
    parser.add_argument("--shear", type=float, default=2e15)
    args = parser.parse_args()
    print(json.dumps(compare(args.n, args.layers, args.shear), allow_nan=False))
