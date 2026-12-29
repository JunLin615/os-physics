"""Infer lower tangential stiffness from differential y rotation at known bath conditions."""
import argparse
import json

if __package__:
    from .bath_bow import model
else:
    from bath_bow import model


def case(layers=4, order=2, inner=False):
    solid = model(4, layers, order, 1e14)
    del solid["kind"], solid["delta_K"]
    faces = [patch["faces"] for patch in solid["foundations"]]
    assembly = dict(kind="assembly", structure=solid, conductivity_W_mK=[6],
                    triangles=faces[0], reference_K=300, fixed_K={},
                    absorption=dict(frame="bench", source="dark", points_m=[[0,0,0]],
                                    power_W=[0], total_W=0),
                    thermal_baths=[dict(faces=f, h_W_m2K=h, bath_K=t) for f,h,t in
                                   zip(faces, (24000.,12000.), (307.,301.))],
                    observe=sorted({i for face in faces[1] for i in face}))
    nodes = solid["nodes_m"]
    row = [nodes.index([x*.00025,.0005,.001]) for x in range(5)]
    runs = []
    # python benchmarks/bath_hex.py --n 8 --layers 6 --shear 2e14
    for i, value in enumerate((-2.8392519348735338e-05, -1.0665465143826675e-05)):
        path = f"structure/delta_y_rad/{row[i]}/{row[2]}/{row[4-i]}"
        runs.append(dict(name=("full","inner")[i], model=assembly, holdout=bool(i) != inner,
                         bindings={"structure/foundations/0/tangent_N_m3":"shear"},
                         observations=[dict(path=path, value=value, sigma=5e-8)]))
    return dict(source="Synthetic Q2 8x8x6, assigned independent 50 nrad errors, no noise",
                initial=dict(shear=1e14), experiments=runs)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--layers", type=int, default=4)
    parser.add_argument("--order", type=int, default=2)
    parser.add_argument("--inner", action="store_true")
    args = parser.parse_args()
    print(json.dumps(case(args.layers, args.order, args.inner), allow_nan=False))
