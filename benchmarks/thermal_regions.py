"""Opposite hidden temperature perturbations on one clamped P2 brick."""
import argparse
import json

import numpy as np

from os_physics import mesh, solve, thermal_overlap


def case(sign):
    box = dict(size_m=[.02, .01, .01], frame="plate")
    a = mesh.solve([6, 1, 1], **box)
    b = mesh.solve([1, 1, 1], **box)
    rise = 10+sign*np.tile([0., 1., -4., 6., -4., 1., 0.], 4)
    heat = thermal_overlap.solve(a, b, rise, 1e6)
    data = {key: b[key] for key in ("nodes_m", "tetrahedra", "frame")}
    data.update({key: heat[key] for key in ("cell_mean_K", "cell_covariance_K", "cell_variance_K2")})
    # The last vertex of cell 0 is its only vertex at x=L.
    sub = .5*np.eye(4)
    sub[:, 3] += .5
    sub[3] = [5/12, 0., 0., 7/12]
    return dict(data, kind="solid", order=2, fixed=list(range(24)), material_ids=[0]*6,
                materials=[dict(E_Pa=70e9, nu=.25, alpha_per_K=1e-5)], energy_audit=True,
                thermal_regions=dict(inner=dict(cell=0, barycentric=sub.tolist())))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", type=int, choices=(-1, 1))
    sign = parser.parse_args().emit
    if sign:
        print(json.dumps(case(sign), allow_nan=False))
    else:
        for s in (1, -1):
            r = solve(case(s))
            print(json.dumps(dict(sign=s, solid_J=r["elastic_energy"]["solid_J"],
                                  bound=r["thermal_regions"]["inner"],
                                  exact_clamped_xx_Pa=-1.4e6*(10+s*4.75)), allow_nan=False))
