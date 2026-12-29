"""Bias in inferred conductivity from one measured power and a reconstructed gradient."""
import argparse
import json

from os_physics import solve
from os_physics.identify import solve as fit

if __package__:
    from .enthalpy_wave import END, L, V, reference, rise
else:
    from enthalpy_wave import END, L, V, reference, rise


def study(n, mode):
    if n < 2 or n % 2:
        raise ValueError("need even n with an internal midplane")
    mesh = solve(dict(kind="mesh", frame="bench", shape=[1, 1, n], size_m=[L]*3))
    points = mesh["nodes_m"]
    levels = {p[2]: 300+rise((p[2]+V*END)/L) for p in points}
    structure = dict(frame="bench", nodes_m=points, tetrahedra=mesh["tetrahedra"],
                     materials=[dict(E_Pa=7e10, nu=.23)], material_ids=[0]*(6*n),
                     fixed=[3*i+d for i in mesh["node_sets"]["z-"] for d in range(3)])
    sections = {side: dict(origin_m=[0, 0, L/2], normal=[0, 0, 1], side=side, tolerance_m=1e-14)
                for side in ("minus", "plus")}

    def experiment(held):
        # Condition on the exact sampled temperatures. The held-out
        # affine profile has no interpolation error in the gradient.
        temp = {str(i): (300+1000*(p[2]-L/2) if held else levels[p[2]]) for i, p in enumerate(points)}
        model = dict(kind="assembly", structure=structure, reference_K=300, fixed_K=temp,
                     conductivity_W_mK=[4.], absorption=None, triangles=[], observe=mesh["node_sets"]["z+"],
                     conductivity_law=dict(reference_K=[300], slope_W_mK2=[.08], range_K=[[290, 360]]),
                     heat_sections=sections)
        weights = {f"heat_sections/{side}/net_W": .5 if mode == "mean" else 1.
                   for side in sections if mode == "mean" or side == mode}
        return dict(name="affine" if held else "wave", model=model, holdout=held,
                    bindings={"conductivity_W_mK/0": "k"},
                    observations=[dict(weights=weights, value=-.4 if held else reference()["mid_W"], sigma=.002)])

    return dict(source="synthetic exact vertex temperatures, one 2 mW independent sensor per profile",
                initial=dict(k=4.), experiments=[experiment(False), experiment(True)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", type=int)
    parser.add_argument("--mode", choices=["minus", "plus", "mean"], default="mean")
    args = parser.parse_args()
    if args.emit is not None:
        print(json.dumps(study(args.emit, args.mode)))
    else:
        for n in (2, 4, 8):
            for mode in ("minus", "plus", "mean"):
                r = fit(**study(n, mode))
                print(json.dumps(dict(n=n, mode=mode, k=r["estimates"][0], std=r["std"][0],
                                      held_z=r["holdout"][0]["prediction_z"])))
