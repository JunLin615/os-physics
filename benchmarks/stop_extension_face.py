"""Compare clipped P1 and sampled stop equilibrium at a common ramp extension."""
import argparse
import json

import numpy as np
from scipy.optimize import minimize_scalar

from benchmarks.stop_extension import coefficients, moments
from benchmarks.stop_footprint import geometry, traction
from os_physics import solve


def crest(modes=128):
    """Local maximum on the late ramp. No global extremum certificate."""
    def strain(t):
        mean, square = moments(coefficients(np.array([t]), modes)[0])
        return 17.5*mean-2*square

    fit = minimize_scalar(lambda t: -strain(t), bounds=(5., 9.), method="bounded",
                          options={"xatol": 1e-10})
    if not fit.success or not 5. < fit.x < 9.:
        raise ValueError("unresolved interior crest")
    # Select the smaller uniform rise yielding the same mean free strain.
    rise = -2*fit.fun/(17.5+np.sqrt(17.5**2+8*fit.fun))
    return dict(time_s=float(fit.x), axial_extension_m=float(-.02e-6*fit.fun),
                equivalent_rise_K=float(rise), modes=modes)


def case(axial, transverse, depth, gap_nm, state):
    s = geometry(transverse, transverse, 0, axial)
    nodes = np.asarray(s["nodes_m"])
    stop, = s["stops"]
    stop["gap_m"] = gap_nm*1e-9
    if depth is None:
        del stop["subdivisions"]
        stop["clip_P1"] = True
    else:
        stop["subdivisions"] = depth
    s["loads_N"] = traction(nodes, stop["faces"], (1, 1), .5).tolist()
    s["delta_K"] = [state["equivalent_rise_K"]]*len(nodes)
    s["metadata"] = dict(source="Synthetic end-equivalent uniform strain, not interior stress",
                         **state)
    return s


def study(axial=3, transverse=1, gap_nm=425., depths=(0, 1), modes=128):
    state = crest(modes)
    detached = case(axial, transverse, None, gap_nm, state)
    stop, = detached.pop("stops")
    ids = np.unique(stop["faces"])
    u = np.asarray(solve(detached)["displacement_m"])[ids]
    normal = np.asarray(stop["normal"])
    offset = u @ (normal/np.linalg.norm(normal))
    # Affine P1 projections attain a maximum at a triangle vertex.
    rows = []
    for depth in [None, *depths]:
        s = case(axial, transverse, depth, gap_nm, state)
        try:
            result = solve(s)
            face, = result["stop_resultants"]
            rows.append(dict(depth=depth, compression_N=-face["normal_force_N"],
                             active_area_m2=face["active_area_m2"], samples=face["samples"],
                             residual_N=result["residual_N"], iterations=result["stop_iterations"]))
        except (RuntimeError, ArithmeticError, ValueError, np.linalg.LinAlgError) as exc:
            rows.append(dict(depth=depth, unresolved=str(exc)))
    return dict(axial=axial, transverse=transverse, gap_nm=gap_nm, crest=state,
                detached_vertex_max_m=float(max(offset)), rows=rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--axial", type=int, default=3)
    p.add_argument("--transverse", type=int, default=1)
    p.add_argument("--gap-nm", type=float, default=425.)
    p.add_argument("--emit", action="store_true")
    a = p.parse_args()
    params = a.axial, a.transverse
    data = (case(*params, None, a.gap_nm, crest()) if a.emit
            else study(*params, a.gap_nm))
    print(json.dumps(data, allow_nan=False))
