"""Manufactured thermoelastic solution on a sheared heat spreader."""
import argparse
import json
from itertools import combinations

import numpy as np

from scipy.sparse.linalg import spsolve

from os_physics import solid, solve


L = .01
SHEAR = .5
ALPHA = 1e-5
A, B = 20., 30.


def model(n, order=2, restrained=False):
    mesh = solve(dict(kind="mesh", shape=[n]*3, size_m=[L]*3, frame="bench"))
    x = np.array(mesh["nodes_m"])
    x[:, 1] += SHEAR*x[:, 2]
    cells = mesh["tetrahedra"]
    cold = mesh["node_sets"]["z-"]
    material = dict(E_Pa=7e10, nu=.23,
                    principal_expansion=dict(axes=np.eye(3).tolist(), alpha_per_K=[0,0,ALPHA]),
                    alpha_law=dict(slope_per_K2=[0,0,.02*ALPHA], range_delta_K=[-10,60]))
    structure = dict(nodes_m=x.tolist(), tetrahedra=cells, material_ids=[0]*len(cells),
                     materials=[material], frame="bench", order=order,
                     fixed=[3*i+d for i in cold for d in range(3)])

    if restrained:
        if n < 2:
            raise ValueError("separate the two restrained faces by at least two cells")
        beta = 2e-5
        lateral = -material["nu"]*beta
        expansion = [lateral, beta, ALPHA+lateral]
        material["principal_expansion"]["alpha_per_K"] = expansion
        material["alpha_law"]["slope_per_K2"] = [.02*a for a in expansion]
        # Constrain y on side rails only. Locking y on the base too would
        # constrain some diagonal P2 edge midpoints between different planes.
        structure["fixed"] = [3*i+d for i in cold for d in (0,2)]
        for side in ("y-", "y+"):
            structure["fixed"].extend(3*i+1 for i in mesh["node_sets"][side])

    def applied(face, inward, gradient):
        return dict(surface_flux=dict(faces=mesh["faces"][face], source="synthetic",
                                      inward_W_m2=inward, gradient_W_m3=gradient, origin_m=[0]*3))

    # Reference matrix F diag(2,3,4) F^T makes the inclined y faces insulating.
    k = np.array([[2.,0,0],[0,3+4*SHEAR**2,4*SHEAR],[0,4*SHEAR,4]])
    return dict(kind="assembly", structure=structure, triangles=[], absorption=None,
                conductivity_W_mK=[k.tolist()], reference_K=300,
                conductivity_law=dict(reference_K=[300], slope_W_mK2=[(.02*k).tolist()],
                                      range_K=[[290,360]]),
                fixed_K={str(i):300 for i in cold}, observe=mesh["node_sets"]["z+"],
                additional_sources=dict(top=applied("z+",4*A/L,[4*B/L**2,0,0]),
                                        right=applied("x+",0,[0,0,2*B/L**2]),
                                        left=applied("x-",0,[0,0,-2*B/L**2])))


def exact(x):
    X, _, Z = (x/L).T
    potential = Z*(A+B*X)
    rise = 2*potential/(1+np.sqrt(1+.04*potential))
    u = ALPHA*L*np.column_stack((-B*Z**3/6, np.zeros_like(Z), (A+B*X)*Z**2/2))
    q = -np.column_stack((2*B*Z, 4*SHEAR*(A+B*X), 4*(A+B*X)))/L
    return rise, u, q


def exact_load_solution(s):
    """Keep the same stiffness and integrate the prescribed continuum eigenstrain."""
    material = s["materials"][0]
    E, nu = material["E_Pa"], material["nu"]
    x, stiffness, load, free, records, _ = solid._assemble(
        **dict(s, materials=[dict(E_Pa=E, nu=nu)]))
    # D times the free strain per kelvin of potential.
    expansion = np.array(material["principal_expansion"]["alpha_per_K"])
    diagonal = E/(1+nu)*(expansion + nu/(1-2*nu)*expansion.sum())
    # Five-point degree-three rule integrates quadratic eigenstrain times
    # linear P2 gradients. Build shape derivatives on the reference simplex.
    bary = np.vstack((np.full(4,.25), np.full((4,4),1/6)+np.eye(4)/3))
    weights = np.array([-.8]+[.45]*4)
    deriv = np.eye(4)
    if s["order"] == 2:
        edges = [4*(bary[:, i, None]*deriv[j]+bary[:, j, None]*deriv[i])
                 for i,j in combinations(range(4),2)]
        deriv = np.concatenate(((4*bary[:,:,None]-1)*deriv, np.stack(edges,axis=1)), axis=1)
    for cell, (ids, _, _, _, volume) in zip(s["tetrahedra"], records):
        xyz = x[cell]
        gradients = np.linalg.inv(np.column_stack((np.ones(4), xyz)))[1:].T
        X, _, Z = (bary @ xyz / L).T
        strain = Z*(A+B*X)
        integrated = (weights*strain) @ np.broadcast_to(deriv @ gradients, (5,len(ids)//3,3)).reshape(5,-1)
        load[ids] += volume*integrated*np.tile(diagonal,len(ids)//3)
    u = np.zeros_like(load)
    u[free] = spsolve(stiffness[free][:,free], load[free])
    return u.reshape(-1,3)[:len(x)]


def rail_audit(s, fields, scale=None):
    """Compare centroid stress and right rail force and first moments."""
    x = np.array(s["nodes_m"])
    force = np.array(fields["reaction_N"])[:,1]
    if "mid_edges" in fields:
        x = np.vstack((x, x[fields["mid_edges"]].mean(axis=1)))
        force = np.r_[force, np.array(fields["mid_reaction_N"])[:,1]]
    on_rail = np.isclose(x[:,1]-SHEAR*x[:,2], L, atol=1e-14, rtol=0)
    total = force[on_rail].sum()
    center = force[on_rail] @ x[on_rail]/total
    material = s["materials"][0]
    if scale is None:
        beta = material["principal_expansion"]["alpha_per_K"][1]
        scale = -material["E_Pa"]*beta
    target = scale*L**2*(A+B/2)/2
    X, _, Z = (x[s["tetrahedra"]].mean(axis=1)/L).T
    error = np.array(fields["stress_Pa"])
    error[:,1] -= scale*Z*(A+B*X)
    return dict(exact_N=target, force_N=float(total), residual_N=float(force.sum()),
                center_xz_m=center[[0,2]].tolist(),
                exact_xz_m=[L*(A/2+B/3)/(A+B/2), 2*L/3],
                max_component_error_MPa=float(np.max(abs(error))*1e-6))


def compare(n, order=2, restrained=False):
    case = model(n, order, restrained)
    result = solve(case)
    s = case["structure"]
    x = np.array(s["nodes_m"])
    rise, u, _ = exact(x)
    _, _, q = exact(x[s["tetrahedra"]].mean(axis=1))
    control = solve(dict(kind="solid", **s, delta_K=rise.tolist()))
    # Use the same two corners across every refinement.
    left, right = case["observe"][0], case["observe"][n]

    def slope(displacement):
        return 1e6*(displacement[right][2]-displacement[left][2])/L

    target = slope(u)
    exact_load = slope(exact_load_solution(s))
    probe = slope(control["displacement_m"])
    fields = result["structure"]
    reading = slope(fields["displacement_m"])
    return dict(n=n, order=order, balance_W=result["balance_W"],
                **({"rail": rail_audit(s, fields)} if restrained else {}),
                max_node_error_K=float(np.max(abs(result["temperature_K"]-(300+rise)))),
                rms_cell_flux_error_W_m2=float(np.sqrt(np.mean(np.sum((result["flux_W_m2"]-q)**2, axis=1)))),
                max_vertex_error_nm=float(1e9*np.max(np.linalg.norm(fields["displacement_m"]-u, axis=1))),
                max_centroid_stress_MPa=float(1e-6*np.max(np.abs(fields["stress_Pa"]))),
                slope_ppm=reading, exact_ppm=float(target),
                conduction_error_ppm=reading-probe, interpolation_error_ppm=float(probe-exact_load),
                solid_error_ppm=float(exact_load-target))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", type=int)
    parser.add_argument("--restrained", action="store_true")
    parser.add_argument("--jumps", type=int, default=0, help="report largest interior flux jumps in emitted case")
    args = parser.parse_args()
    if args.emit is not None:
        case = model(args.emit, restrained=args.restrained)
        if args.jumps:
            case["structure"]["traction_jump_count"] = args.jumps
            case["flux_jump_count"] = args.jumps
        print(json.dumps(case))
    else:
        for n in ((2,4,6) if args.restrained else (1,2,4,6)):
            for order in (1,2):
                print(json.dumps(compare(n,order,args.restrained)))
