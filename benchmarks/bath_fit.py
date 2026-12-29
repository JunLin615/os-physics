"""Generate synthetic tetrahedron readings independently of the forward code."""
import argparse
import json

import numpy as np
from scipy.linalg import expm


def reference(power, bath, initial=None):
    # Right tetrahedron, 1 mm legs. Conductance in mW/K, load in mW.
    # Each face adds h*A/12 times (I + 11^T), coefficients 1 and 0.5.
    H = np.array([[6,0,.5,-.5], [0,3,1,0], [.5,1,4,.5], [-.5,0,.5,2]])
    load = np.array([power,0,0,0]) + (bath-300)*np.array([2,0,2,2])
    equilibrium = np.linalg.solve(H, load)
    if initial is None:
        return equilibrium
    # 0.1 mJ/K per vertex. Propagate through 0.1 s.
    return equilibrium + expm(-H) @ (initial-equilibrium)


def experiment(name, bath, load, steps=0):
    face = [0,2,1]
    solid = dict(frame="bench", nodes_m=[[0,0,0],[.001,0,0],[0,.001,0],[0,0,.001]],
                 tetrahedra=[[0,1,2,3]], material_ids=[0], materials=[dict(E_Pa=70e9, nu=.25)],
                 fixed=[], foundations=[dict(faces=[face], normal_N_m3=1e12, tangent_N_m3=1e12)],
                 tractions=[[face, [load,0,-load]]])
    model = dict(kind="assembly", structure=solid, conductivity_W_mK=[6],
                 triangles=[face], reference_K=300, observe=[0,1,2], fixed_K={},
                 absorption=dict(frame="bench", source="synthetic nodal heater",
                                 points_m=[[0,0,0]], power_W=[.006], total_W=.006),
                 thermal_baths=[dict(faces=[face], h_W_m2K=2e4, bath_K=300),
                                dict(faces=[[0,3,2]], h_W_m2K=2e4, bath_K=bath)])
    bindings = {"thermal_baths/0/h_W_m2K":"base", "thermal_baths/1/h_W_m2K":"side",
                "structure/foundations/0/normal_N_m3":"normal",
                "structure/foundations/0/tangent_N_m3":"tangent"}
    # Uniform traction on the foundation produces pure translation.
    rows = [dict(path="structure/displacement_m/3/0", value=load/5e11, sigma=1e-9),
            dict(path="structure/displacement_m/3/2", value=-load/2e12, sigma=1e-9)]
    if steps:
        model.update(initial_K=[300]*4, capacity_J_m3K=[2.4e6],
                     times_s=np.linspace(0,.2,2*steps+1).tolist(),
                     power_scale=[1]*steps+[0]*steps)
        model["thermal_baths"][1]["bath_K"] = [300]*steps+[bath]*steps
        hot = reference(6, 300, np.zeros(4))
        cold = reference(0, bath, hot)
        rows += [dict(path=f"history_K/{index}/{node}", value=float(300+delta[node]), sigma=.01)
                 for index, delta in [(steps,hot),(2*steps,cold)] for node in (1,3)]
    else:
        rows.append(dict(path="temperature_K/0", value=float(300+reference(6,bath)[0]), sigma=.01))
    return dict(name=name, model=model, bindings=bindings, observations=rows, holdout=bool(steps))


def study(steps):
    if steps < 1:
        raise ValueError("positive steps per half pulse required")
    return dict(source="Synthetic discrete exact response, assigned 10 mK and 1 nm errors, no noise",
                initial=dict(base=2e4, side=2e4, normal=1e12, tangent=1e12),
                experiments=[experiment("equal",300,40000), experiment("warm",303,20000),
                             experiment("pulse",298,-30000,steps)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--steps", type=int, default=8)
    print(json.dumps(study(parser.parse_args().steps), allow_nan=False))
