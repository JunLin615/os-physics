"""Two-sided compliant pixels on a bilinear axial Ritz trace."""
import argparse
from fractions import Fraction as Q
import json

from os_physics.contact_posterior import audit
from os_physics.elastic_roundoff import _solve, _dot
from os_physics.guide_face import face


L, W, E, K, F = Q(1, 64), Q(1, 128), Q(2**36), Q(2**42), Q(1, 2)


def system(n, bias, slope):
    """Zero transverse motion, axial displacement linear through length."""
    if type(n) is not int or n < 1:
        raise ValueError("positive integer pixel count required")
    # Exact integrals of linear hats on each of the two transverse axes.
    mass = [[Q(1, 3), Q(1, 6)], [Q(1, 6), Q(1, 3)]]
    grad = [[1, -1], [-1, 1]]
    corners = [(i, j) for i in (0, 1) for j in (0, 1)]
    A = [[E*W**2/L*mass[i][k]*mass[j][l] +
          E*L/6*(grad[i][k]*mass[j][l]+mass[i][k]*grad[j][l])
          for k, l in corners] for i, j in corners]
    f = [F*(Q(bias, 4)+(2*i-1)*Q(slope, 12)) for i, j in corners]
    mid = [Q(2*i+1, 2*n) for i in range(n)]
    rows = [[s*(y if i else 1-y)*(z if j else 1-z) for i, j in corners]
            for s in (1, -1) for y in mid for z in mid]
    return dict(stiffness_N_m=A, load_N=f, normals=rows,
                gaps_m=[F*L/(E*W**2)]*len(rows), springs_N_m=[K*W**2/n**2]*len(rows))


def study(n, bias, slope):
    return equilibrium(system(n, bias, slope), n, bias, slope, 2)


def equilibrium(data, n, bias, slope, width):
    A, f, B, gaps, springs = (data[key] for key in
        ("stiffness_N_m", "load_N", "normals", "gaps_m", "springs_N_m"))
    state, = _solve(A, [f])
    history = []
    for _ in range(12):
        result = audit(**data, displacement_m=state)
        active = [i for i, cell in enumerate(result["cells"]) if cell["trial_m"] > 0]
        history.append(dict(trial_m=state, loaded=active, changes=result["branch_changes"],
                            unresolved=sum(c["state"] == "unresolved" for c in result["cells"]),
                            dual_norm_squared_J=result["dual_norm_squared_J"]))
        if result["solution_m"] is not None:
            state = result["solution_m"]
            break
        tangent = [[a+sum(springs[r]*B[r][i]*B[r][j] for r in active)
                    for j, a in enumerate(row)] for i, row in enumerate(A)]
        rhs = [a+sum(springs[r]*B[r][i]*gaps[r] for r in active) for i, a in enumerate(f)]
        state, = _solve(tangent, [rhs])
    report = dict(n=n, bias=bias, slope=slope, iterations=history, verified=False)
    if result["solution_m"] is None:
        return report
    reactions = []
    for side, s in enumerate((1, -1)):
        trace = [state[i:i+width] for i in range(0, len(state), width)]
        means, _, _ = face(W, K, n, trace, nx=s, ny=0, free_m=-gaps[0])
        flat = tuple(x for row in means for x in row)
        if flat != result["solution_penetration_m"][side*n*n:(side+1)*n*n]:
            raise ArithmeticError("independent face integration differs")
        reactions.append(dict(loaded=sum(x > 0 for x in flat), tangent=sum(x == 0 for x in flat),
                              force_N=springs[0]*sum(max(0, x) for x in flat)))
    constant = (0, 1, width, width+1)
    base = sum(_dot(A[i], state) for i in constant)
    defect = sum(f[i] for i in constant)-base-reactions[0]["force_N"]+reactions[1]["force_N"]
    if defect:
        raise ArithmeticError("axial equilibrium failed")
    return dict(report, verified=True, solution_m=state, reactions=reactions, base_N=base,
                defect_N=defect)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pixels", type=int, default=16)
    n = parser.parse_args().pixels
    print(json.dumps([study(n, a, b) for a, b in ((1, 0), (1, 1), (0, 16), (0, -16))],
                     default=str, allow_nan=False))
