"""Frozen balanced friction load, refining depth alone below the same x+ face."""
import json
import math

import numpy as np
from scipy.sparse import bmat, csr_matrix, diags
from scipy.sparse.linalg import expm_multiply

from os_physics import _sparse, assembly, mesh
from .shoe_strip_balance import compare as balance


def compare(depth=8, power=2., divisions=2, level=2, duration_s=.001, tensor_mass=False, *, width_m=.001):
    """Insulated solid under constant first-stroke power. Compare whole-face means."""
    if (type(depth) is not int or depth < 1 or not 0 < power < math.inf
            or not 0 < duration_s < math.inf):
        raise ValueError("positive depth count, grading exponent and duration required")
    if not 0 < width_m <= .01:
        raise ValueError("strip width in (0, 0.01] m required")
    source = balance(divisions, level)
    shear = source["shear"]
    size = [.02, .01, .01]
    grid = mesh.solve([depth, divisions, divisions], size, "bench",
                      axis_fractions={"x": 1-np.linspace(1., 0., depth+1)**power})
    x = np.array(grid["nodes_m"])
    cells = np.array(grid["tetrahedra"])
    ids = grid["node_sets"]["x+"]
    # Verify the material chart before reusing the interface vector.
    original = mesh.solve([divisions]*3, size, "bench")
    old = np.array(original["nodes_m"])[source["nodes"]]
    if not np.array_equal(old, x[ids]):
        raise ValueError("incompatible material coordinates")
    energy = np.zeros(len(x))
    energy[ids] = shear["nodal_loss_J"]
    H, _, mass = assembly._conduction(x, cells, [0]*len(cells), np.array([10.]),
                                      [0., duration_s], [1e6])
    faces = np.array(grid["faces"]["x+"])
    if tensor_mass:
        # Replace tetrahedron vertex shares by face-triangle vertex
        # shares times 1D trapezoidal dual lengths.
        widths = np.diff(np.unique(x[:, 0]))
        dual = (np.r_[0., widths]+np.r_[widths, 0.])/2
        area = size[1]*size[2]*np.bincount(faces.ravel())[ids]/faces.size
        mass = 1e6*np.kron(area, dual)
    implicit = _sparse.factor(diags(mass)+duration_s*H, "check thermal storage")(energy)
    # Augment by a constant source coordinate for the exponential action.
    generator = bmat([[-duration_s*diags(1/mass) @ H, csr_matrix((energy/mass)[:, None])],
                      [None, csr_matrix((1, 1))]], format="csr")
    continuous = expm_multiply(generator, np.r_[np.zeros(len(x)), 1.])[:-1]
    from os_physics.contact_heat import _positive
    strip = np.zeros(len(x))
    for face in faces:
        for tri in _positive(width_m-x[face, 1]):
            strip[face] += abs(np.linalg.det(tri))*tri.mean(axis=0)
    strip /= strip.sum()
    averages = [float(field[faces].mean()) for field in (implicit, continuous)]
    # Integrating over insulated lateral walls kills lateral diffusion.
    # At the heated face the BE resolvent has an insulated rear coth.
    length = math.sqrt(1e-5*duration_s)
    scale = energy.sum()/(size[1]*size[2]*duration_s)*length/10.
    return dict(tensor_mass=tensor_mass, depth=depth, power=power, divisions=divisions,
                level=level, duration_s=duration_s, width_m=width_m,
                strip_implicit_K=float(strip @ implicit), strip_continuous_K=float(strip @ continuous),
                load_J=float(energy.sum()), pair_exceeded=source["pair_exceeded"],
                surface_element_m=float(size[0]/depth**power),
                implicit_K=averages[0], continuous_K=averages[1],
                slab_implicit_K=float(scale/math.tanh(size[0]/length)),
                half_space_continuous_K=float(2*scale/math.sqrt(math.pi)),
                defects_J=[float(mass @ t-energy.sum()) for t in (implicit, continuous)])


if __name__ == "__main__":
    for depth, power in ((8, 1.), (8, 2.), (16, 2.), (32, 2.), (64, 2.)):
        for tensor in (False, True):
            print(json.dumps(compare(depth, power, tensor_mass=tensor), allow_nan=False))
