"""Identify end-face motion before comparing an external cantilever spectrum."""
import argparse
import json

import numpy as np
from scipy.optimize import brentq

from os_physics import solve
from os_physics.support_drive import quadratic_nodes

# Public numerical facts from J. Bleyer, COMET-FEniCS, Nx=400 table.
SOURCE = "https://comet-fenics.readthedocs.io/en/latest/demo/modal_analysis_dynamics/cantilever_modal.html"
PUBLIC_HZ = [2.04991, 4.04854, 12.81504, 25.12717, 35.74168, 66.94816]


def model(n):
    mesh = solve(dict(kind="mesh", frame="beam", shape=[20*n, n, 2*n], size_m=[20., .5, 1.]))
    return dict(kind="solid_modes", order=2, frame="beam", modes=8,
                nodes_m=mesh["nodes_m"], tetrahedra=mesh["tetrahedra"],
                materials=[dict(E_Pa=1.e5, nu=0., rho_kg_m3=.001)],
                material_ids=[0]*len(mesh["tetrahedra"]),
                fixed=[3*i+j for i in mesh["node_sets"]["x-"] for j in range(3)],
                metadata=dict(source=SOURCE, reference="numerical, SI interpretation"))


def end_projection(points, modes):
    """Projection of end displacements onto translations and axial twist."""
    centered = points-points.mean(axis=0)
    spin = np.cross([1., 0., 0.], centered)
    spin /= np.linalg.norm(spin)
    translation = modes.sum(axis=1)/np.sqrt(len(points))
    twist = np.einsum("mnc,nc->m", modes, spin)
    return np.column_stack((translation, twist))


def bending(rank, thickness):
    a = brentq(lambda x: np.cos(x)+1/np.cosh(x), (rank-1)*np.pi, rank*np.pi)
    return a*a/(2*np.pi*20**2)*thickness*np.sqrt(1.e5/(12*.001))


def torsion():
    # Saint-Venant rectangular torsion constant, odd Fourier terms.
    odd = np.arange(1., 200., 2.)
    width, depth = 1., .5
    ratio = np.tanh(odd*np.pi*width/(2*depth)) / odd**5
    J = width*depth**3/3*(1-192*depth/(width*np.pi**5)*ratio.sum())
    polar = width*depth*(width**2+depth**2)/12
    return np.sqrt(5.e4*J/(.001*polar))/(4*20)


def compare(n):
    case = model(n)
    result = solve(case)
    xyz = quadratic_nodes(case["nodes_m"], case["tetrahedra"])
    end = xyz[:, 0] == 20.
    shapes = np.asarray(result["mode_shapes"])[:, end]
    projection = end_projection(xyz[end], shapes)
    fractions = projection**2/np.sum(shapes**2, axis=(1, 2))[:, None]
    ranks = [0, 0, 0, 0]
    rows = []
    for i, (hz, frac) in enumerate(zip(result["frequency_Hz"], fractions)):
        j = int(np.argmax(frac))
        ranks[j] += 1
        beam = bending(ranks[j], [.0, .5, 1.][j]) if j in (1, 2) else None
        twist = (2*ranks[j]-1)*torsion() if j == 3 else None
        published = PUBLIC_HZ[i] if i < len(PUBLIC_HZ) else None
        rows.append(dict(mode=i+1, end_fractions=frac.tolist(), dominant=["x", "y", "z", "twist"][j],
                         p2_Hz=hz, public_by_index_Hz=published, bending_Hz=beam, torsional_Hz=twist,
                         mass_fraction_y=result["effective_mass_kg"][i][1]/result["mass_kg"]))
    # Last three modes form the tested cluster. Equal independent per-node noise
    # gives the same variance to each orthonormal end projection.
    cluster = projection[-3:, 1:].T
    sensors = {}
    for count in range(1, 4):
        gains = np.linalg.svd(cluster[:count], compute_uv=False)
        sensors["yzt"[:count]] = dict(singular_values=gains.tolist(),
                                         nullity=3-int(np.linalg.matrix_rank(cluster[:count])))
    return dict(modes=rows, cluster=sensors)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--n", type=int, default=1)
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    print(json.dumps(model(args.n) if args.emit else compare(args.n), allow_nan=False))
