"""Compare face slopes under fixed, analytically known asymmetric heating."""
import argparse
import json

import numpy as np

from os_physics import solve

if __package__:
    from .bath_asymmetric import temperature
else:
    from bath_asymmetric import temperature


def model(n, layers, order, shear, mirror=True):
    if n < 2 or n % 2 or layers < 2 or layers % 2:
        raise ValueError("use even in-plane and thickness counts of at least two")
    mesh = solve(dict(kind="mesh", frame="bench", shape=[n,n,layers], size_m=[.001]*3,
                      mirror_axes="xyz" if mirror else ""))
    nodes = np.array(mesh["nodes_m"])
    bottom, top, _ = temperature((307.,301.))
    rise = bottom-300+(top-bottom)*nodes[:,2]/.001
    solid = dict(kind="solid", frame="bench", nodes_m=mesh["nodes_m"],
                 tetrahedra=mesh["tetrahedra"], material_ids=[0]*len(mesh["tetrahedra"]),
                 materials=[dict(E_Pa=70e9, nu=.25, alpha_per_K=2e-5)], fixed=[],
                 order=order, delta_K=rise.tolist())
    if shear is None:
        # Three separated corner pins remove six rigid modes without locking edges.
        for point, axes in [([0,0,0], (0,1,2)), ([.001,0,0], (1,2)), ([0,.001,0], (2,))]:
            index = mesh["nodes_m"].index(point)
            solid["fixed"].extend(3*index+c for c in axes)
    else:
        solid["foundations"] = [
            dict(faces=mesh["faces"]["z-"], normal_N_m3=2e12, tangent_N_m3=shear),
            dict(faces=mesh["faces"]["z+"], normal_N_m3=5e12, tangent_N_m3=2e12)]
    return solid


def measure(solid):
    result = solve(solid)
    points = np.array(solid["nodes_m"])
    ids = np.flatnonzero((points[:,1] == .0005) & (points[:,2] == .001)
                         & np.isin(points[:,0], [0.,.0005,.001]))
    ids = ids[np.argsort(points[ids,0])]
    left, middle, right = np.array(result["displacement_m"])[ids,2]
    # Small-angle +y rotation equals minus the x slope of z motion.
    return dict(dofs=result["dofs"], delta_y_rad=float((2*middle-left-right)/.0005),
                common_y_rad=float((left-right)/.001), residual_N=result["residual_N"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", action="store_true")
    parser.add_argument("--plain", action="store_true")
    parser.add_argument("--n", type=int, default=4)
    parser.add_argument("--layers", type=int, default=2)
    parser.add_argument("--order", type=int, default=2)
    parser.add_argument("--shear", type=float, help="lower tangential stiffness in N/m³, omit for free")
    args = parser.parse_args()
    case = model(args.n, args.layers, args.order, args.shear, not args.plain)
    print(json.dumps(case if args.emit else measure(case), allow_nan=False))
