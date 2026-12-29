"""Surface heating, projection, 3D heat flow and a mean-expansion invariant."""
import json
import numpy as np
from os_physics import solve

L = .01
ALPHA, K, Q = 2e-5, 10., 1e4


def heated_cube(n):
    if n < 2 or n % 2:
        raise ValueError("use a positive even number of cells along each edge")
    mesh = solve(dict(kind="mesh", shape=[n]*3, size_m=[L]*3, frame="bench"))
    sets = mesh["node_sets"]
    structure = {k: mesh[k] for k in ("frame", "nodes_m", "tetrahedra")}
    structure.update(fixed=[3*i+j for j, face in enumerate(("x-", "y-", "z-"))
                            for i in sets[face]],
                     materials=[dict(E_Pa=7e10, nu=.25, alpha_per_K=ALPHA)],
                     material_ids=[0]*len(mesh["tetrahedra"]))
    triangles = mesh["faces"]["z+"]
    # Three symmetric quadrature points for each equal-area triangle.
    quadrature = np.eye(3)*.5 + 1/6
    points = (quadrature @ np.array(mesh["nodes_m"])[triangles]).reshape(-1, 3)
    watts = Q * (1 + .8*np.cos(np.pi*points[:, 0]/L)) * L**2 / len(points)
    # Keep the same nine physical observation sites during refinement.
    top = np.array(sets["z+"])
    scaled = 2*np.array(mesh["nodes_m"])[top]/L
    observe = top[np.all(np.isclose(scaled, np.rint(scaled)), axis=1)].tolist()
    return dict(kind="assembly", structure=structure, triangles=triangles,
                absorption=dict(source="synthetic cosine flux", frame="bench",
                                total_W=Q*L**2, points_m=points.tolist(), power_W=watts.tolist()),
                fixed_K={i:300 for i in sets["z-"]}, reference_K=300,
                conductivity_W_mK=[K], observe=observe)


def measure(n):
    case = heated_cube(n)
    out = solve(case)
    nodes = np.array(case["structure"]["nodes_m"])
    x, _, z = nodes.T
    w = np.pi/L
    exact = 300 + Q/K*(z + .8*np.cos(w*x)*np.sinh(w*z)/(w*np.cosh(w*L)))
    temperature_error = out["temperature_K"] - exact
    uz = np.array(out["structure"]["displacement_m"])[:, 2]
    # Area mean of a linear field over equal-area triangles.
    mean = uz[case["triangles"]].mean()
    residual = np.array(out["pose"]["residual_m"])[:, 2]
    return dict(n=n, mapped_W=out["projection"]["mapped_W"],
                max_distance_m=out["projection"]["max_distance_m"], balance_W=out["balance_W"],
                nodal_rms_K=float(np.sqrt(np.mean(temperature_error**2))),
                max_K=float(np.max(abs(temperature_error))),
                mean_growth_m=float(mean), growth_error_m=float(mean-ALPHA*Q*L**2/(2*K)),
                residual_pv_m=float(np.ptp(residual)))


if __name__ == "__main__":
    for n in (2,4,8):
        print(json.dumps(measure(n)))
