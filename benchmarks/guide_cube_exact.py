"""Independent integer stiffness for the 10 mm guide_foundation example only."""
from fractions import Fraction as Q
from itertools import combinations
import json
from math import factorial, prod
from pathlib import Path
from unittest.mock import patch

import numpy as np
import scipy

from os_physics import solve, solid
from os_physics.elastic_roundoff import decompose
from os_physics.stop_exact import project, readout


def _face():
    # Integrate the six quadratic shape functions in unit triangle coordinates.
    polynomials = [[(2, (i,i)), (-1, (i,))] for i in range(3)]
    polynomials.extend([[(4, pair)] for pair in combinations(range(3), 2)])
    def entry(a, b):
        return sum(u*v*(720//factorial(len(i+j)+2))*prod(factorial((i+j).count(k)) for k in range(3))
                   for u, i in a for v, j in b)
    return np.array([[entry(a,b) for b in polynomials] for a in polynomials])


def integer_system(case):
    """Stiffness in units E*h/720; here h=.01 m, nu=0, and G*h/E=1."""
    patch_spec, = case["foundations"]
    if (case["order"] != 2 or case["materials"] != [dict(E_Pa=1e9, nu=0.)]
            or patch_spec["direction"] != [0,0,2] or patch_spec["stiffness_N_m3"] != 1e11
            or not all(b == 3e-6 for _, b in patch_spec["travel_m"])):
        raise ValueError("reference applies only to the guide foundation example")
    xyz = np.array(case["nodes_m"]) / .01
    if not np.isin(xyz, [0,1]).all():
        raise ValueError("expected unit cube vertices")
    xyz = xyz.astype(np.int64)
    cells = case["tetrahedra"]
    edges = sorted({tuple(sorted(e)) for cell in cells for e in combinations(cell, 2)})
    indices = {e:i+len(xyz) for i,e in enumerate(edges)}
    matrix = np.zeros((3*(len(xyz)+len(edges)),)*2, dtype=np.int64)

    def local(ids):
        return np.array(ids+[indices[tuple(sorted(pair))] for pair in combinations(ids,2)])

    for cell in cells:
        a, b, c = xyz[cell[1:]]-xyz[cell[0]]
        determinant = int(a @ np.cross(b,c))
        if abs(determinant) != 1:
            raise ValueError("expected unit determinant tetrahedron")
        base = np.stack((np.cross(b,c), np.cross(c,a), np.cross(a,b)))*determinant
        slopes = np.vstack((-base.sum(axis=0),base))
        # Each quadratic gradient is affine, stored at its four vertices.
        gradient = np.zeros((10,4,3),dtype=np.int64)
        for i in range(4):
            gradient[i] = -slopes[i]
            gradient[i,i] = 3*slopes[i]
        for edge,(i,j) in enumerate(combinations(range(4),2),4):
            gradient[edge,i] = 4*slopes[j]
            gradient[edge,j] = 4*slopes[i]
        # Integral lambda_i lambda_j = (1+delta_ij)/120.
        pairs = np.einsum("ikb,jka->iajb", gradient, gradient+gradient.sum(axis=1,keepdims=True))
        dots = np.einsum("iaja->ij",pairs)
        block = pairs+np.einsum("ij,ab->iajb",dots,np.eye(3,dtype=np.int64))
        dofs = (3*local(cell)[:,None]+np.arange(3)).ravel()
        matrix[np.ix_(dofs,dofs)] += 3*block.reshape(30,30)
    for face in case["foundations"][0]["faces"]:
        dofs = 3*local(face)+2
        matrix[np.ix_(dofs,dofs)] += _face()
    # Exact static check in half-micrometres. P2 constant traction
    # integrates to zero on vertices and one third of face area on edges.
    twice_z = np.r_[2*xyz[:,2], xyz[edges,2].sum(axis=1)]
    u = np.zeros(len(matrix), dtype=np.int64)
    u[2::3] = 4-twice_z
    rhs = np.zeros_like(u)
    for face in patch_spec["faces"]:
        rhs[3*local(face)[3:]+2] += 720  # 5 N per edge
    for face, traction in case["tractions"]:
        if traction != [0.,0.,-1e5]:
            raise ValueError("expected uniform compressive traction")
        rhs[3*local(face)[3:]+2] -= 240  # 5/3 N per edge
    if not np.array_equal(matrix @ u, rhs):
        raise ArithmeticError("reference displacement does not solve the assembled system")
    return matrix, rhs, u


def integer_matrix(case):
    return integer_system(case)[0]


def _probe(case, free, terms, faces, direction, arm):
    """Virtual one-way spring at exact tangency relative to the analytic field."""
    edges = sorted({tuple(sorted(e)) for cell in case["tetrahedra"] for e in combinations(cell,2)})
    index = {e:i+len(case["nodes_m"]) for i,e in enumerate(edges)}
    current = {int(i): Q() for i in free}
    report = {}
    for name, values in terms.items():
        for i, v in zip(free, values, strict=True):
            current[int(i)] += v
        total = {}
        for face in faces:
            ids = face+[index[tuple(sorted(pair))] for pair in zip(face, face[1:]+face[:1])]
            xyz = [[current.get(3*i+j, Q()) for j in range(3)] for i in ids]
            p = project(xyz, direction, [0]*6)
            arms = [Q(str(case["nodes_m"][i][arm]))-Q(1,200) for i in face]
            row = readout(Q(1,20000), p, 10**11, arms, depth=5)
            for key, pair in row.items():
                total[key] = list(map(sum, zip(total.get(key, (0,0)), pair)))
        report[name] = {key: list(map(float,pair)) for key,pair in total.items()}
    return report


def _attribution(case, system, matrix, free, load, displacement):
    exact, rhs, u = system
    reference = [[Q(int(k)*10_000_000,720) for k in row] for row in exact[np.ix_(free,free)]]
    labels = [Q(int(k),144) for k in rhs[free]]
    data = decompose(reference, labels, matrix[np.ix_(free,free)], load, displacement)
    expected = tuple(Q(value)-Q(int(t),2_000_000) for value,t in zip(displacement, u[free]))
    if data["error_m"] != expected:
        raise ArithmeticError("force attribution does not reproduce the displacement difference")

    def maxima(terms):
        return {name: float(max(map(abs,values))) for name, values in terms.items()}

    terms = data["displacement_terms_m"]
    top = [face for face, _ in case["tractions"]]
    return dict(top_probe=_probe(case, free, terms, top, (0,0,1), 0),
                side_probe=_probe(case, free, terms, [[1,3,7],[1,7,5]], (1,0,0), 2),
                max_abs_N=maxima(data["force_terms_N"]), max_abs_m=maxima(data["displacement_terms_m"]),
                max_error_m=float(max(map(abs,expected))))


def check():
    case = json.loads((Path(__file__).parents[1]/"examples/guide_foundation.json").read_text())
    system = integer_system(case)
    exact = system[0]
    capture = {}
    fields = solid._fields
    factor = solid._sparse.factor

    def record_system(*args):
        direct = factor(*args)

        def record_load(load):
            capture["load"] = load.copy()
            return direct(load)
        return record_load

    def record(frame, x, k, free, *args):
        capture.update(matrix=k.toarray(), free=free)
        return fields(frame, x, k, free, *args)

    with patch.object(solid, "_fields", record), patch.object(solid._sparse, "factor", record_system):
        out = solve(case)
    matrix, free = capture["matrix"], capture["free"]
    displacement = np.asarray(out["displacement_m"]+out["mid_displacement_m"]).ravel()[free]
    split = _attribution(case, system, matrix, free, capture["load"], displacement)
    delta = matrix-exact*(1.e7/720.)
    zero = exact == 0
    false = (matrix != 0.) & zero
    eig = np.linalg.eigvalsh(exact[np.ix_(free,free)]*(1.e7/720.))
    return dict(attribution=split, numpy=np.__version__, scipy=scipy.__version__, nnz=out["stiffness_nnz"],
                exact_nnz=int(np.count_nonzero(exact)), missing=int(np.count_nonzero((matrix == 0.) & ~zero)),
                spurious=int(false.sum()), max_spurious_N_m=float(abs(matrix[zero]).max()),
                max_entry_delta_N_m=float(abs(delta).max()), min_true_N_m=float(abs(exact[~zero]).min()*1e7/720),
                min_free_eigenvalue_N_m=float(eig[0]), frobenius_delta_N_m=float(np.linalg.norm(delta)))


if __name__ == "__main__":
    print(json.dumps(check(), allow_nan=False))
