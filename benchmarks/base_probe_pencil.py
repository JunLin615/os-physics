"""Enclose P1 eigenspace errors on the ideal rational synthetic grid."""
from fractions import Fraction as Q
import json

import numpy as np
from scipy.linalg import eigh

from os_physics.modal_pencil import certify
from os_physics.solid_modes import _system
from .base_probe_gap import upward
from .base_probe_gate_holdout import COUNT, request


def ideal(structure):
    """Map to 1/300 m lattice and assemble integer element numerators."""
    xyz = np.array(structure["nodes_m"])
    nodes = np.rint(xyz*300).astype(np.int64)
    if (np.max(abs(nodes/300-xyz)) > 1e-15 or any(structure["material_ids"])
            or structure["materials"] != [dict(E_Pa=1200000, nu=.25, rho_kg_m3=1200)]):
        raise ValueError("expected synthetic P1 grid and isotropic material")
    # All cells have edge increments 12, 10, 15 and determinant 1800.
    # V = 1/90000 m³, rho V/20 = 1/1500 kg, lambda = mu = 480000 Pa.
    k = np.zeros((nodes.size, nodes.size), dtype=np.int64)
    m = np.zeros_like(k)
    eye = np.eye(3, dtype=np.int64)
    for ids in structure["tetrahedra"]:
        a, b, c = nodes[ids[1:]]-nodes[ids[0]]
        determinant = a @ np.cross(b, c)
        if abs(determinant) != 1800:
            raise ValueError("unexpected lattice determinant")
        adj = np.stack([np.cross(b,c), np.cross(c,a), np.cross(a,b)])*np.sign(determinant)
        # These gradients are scaled by six.
        g = np.vstack((-adj.sum(axis=0), adj))
        block = (np.einsum("ia,jb->iajb", g, g)+np.einsum("ib,ja->iajb", g, g)
                 + np.einsum("ij,ab->iajb", g@g.T, eye))
        dofs = (3*np.array(ids)[:, None]+np.arange(3)).ravel()
        grid = np.ix_(dofs, dofs)
        k[grid] += block.reshape(12, 12)
        m[grid] += np.kron(np.ones((4,4), int)+np.eye(4, dtype=int), eye)
    return k.astype(object)*Q(4, 27), m.astype(object)*Q(1, 1500)


def study():
    structure = request(True)["structure"]
    free, k, m, _, _ = _system(**structure)
    square, modes = eigh(k, m)
    exact_k, exact_m = ideal(structure)
    grid = np.ix_(free, free)

    def report(mass, stiffness):
        bounds = certify(mass, stiffness, square, modes, COUNT)
        bounds["cut_gap_lower_s2"] = -upward(-bounds.pop("cut_gap_lower_s2"))
        return {key: upward(value) for key, value in bounds.items()}

    # eigh consumes only the lower triangle. Do not average a stored asymmetry away.
    def lower(a):
        return np.tril(a)+np.tril(a, -1).T

    return dict(stored_lower=report(lower(m), lower(k)), ideal=report(exact_m[grid], exact_k[grid]),
                stored_skew_max_N_m=float(abs(k-k.T).max()),
                mass_skew_max_kg=float(abs(m-m.T).max()),
                stiffness_entry_error_N_m=upward(abs(exact_k[grid]-np.vectorize(Q, otypes=[object])(k)).max()),
                mass_entry_error_kg=upward(abs(exact_m[grid]-np.vectorize(Q, otypes=[object])(m)).max()))


if __name__ == "__main__":
    print(json.dumps(study(), allow_nan=False))
