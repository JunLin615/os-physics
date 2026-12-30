"""Continuous-time onset and release of a clipped or sampled P1 stop on [6,8] s."""
import argparse
import json

import numpy as np
from scipy.optimize import brentq

from benchmarks.stop_extension import coefficients, moments
from benchmarks.stop_extension_face import case
from os_physics import solve, _stops


def profile(t, modes):
    """Axial motion and rate. Differentiate the sine moments at fixed truncation."""
    state = coefficients(np.array([t]), modes)[0]
    mean, square = moments(state)
    wave = np.pi*np.arange(1, 2*modes, 2)
    c = state[2:]
    dc = -wave**2/40*c
    rate = 1.+dc @ (2/wave)
    dsquare = 2*mean + 2*t*(rate-1) - 160*(dc @ (1/wave**3)) + c @ dc
    return .02e-6*np.array([17.5*mean-2*square, 17.5*rate-2*dsquare])


def curvature_bound(modes):
    """Upper bound on axial acceleration from pointwise triangle inequalities."""
    tail = coefficients(np.array([6.]), modes)[0, 2:]
    rates = (np.pi*np.arange(1, 2*modes, 2))**2/40
    low, high = 1-tail.sum(), 8+tail.sum()
    tangent = max(abs(17.5-4*low), abs(17.5-4*high))
    speed = max(0., 1-tail @ rates)
    return float(.02e-6*(tangent*(tail @ rates**2)-4*speed**2))


def study(axial=3, transverse=1, gap_nm=425.08, modes=128, depths=(0, 1, 2)):
    bound = curvature_bound(modes)
    if not np.isfinite(gap_nm) or gap_nm < 0 or bound >= 0:
        raise ValueError("need a finite nonnegative gap and strict concavity")
    peak = brentq(lambda t: profile(t, modes)[1], 6., 8.)
    model = case(axial, transverse, 0, gap_nm, dict(equivalent_rise_K=0.))
    stop, = model.pop("stops")
    u = np.asarray(solve(model)["displacement_m"])
    normal = np.asarray(stop["normal"])/np.linalg.norm(stop["normal"])
    offsets = [float(max(u[np.unique(stop["faces"])] @ normal))]
    for depth in depths:
        b, *_ = _stops._samples([dict(stop, subdivisions=depth)], np.asarray(model["nodes_m"]),
                                model["tetrahedra"], None, u.size)
        offsets.append(float(max(b @ u.ravel())))
    rows = []
    for depth, bias in zip([None, *depths], offsets):
        def excess(t):
            return float(bias+normal[0]*profile(t, modes)[0]-stop["gap_m"])

        row = dict(depth=depth, traction_offset_m=bias, peak_excess_m=excess(peak))
        if excess(peak) == 0.:
            row["unresolved"] = "rounded tangency"
        elif excess(peak) < 0.:
            row.update(duration_s=0., positive_interval_s=None)
        else:
            a = 6. if excess(6.) >= 0 else brentq(excess, 6., peak)
            b = 8. if excess(8.) >= 0 else brentq(excess, peak, 8.)
            row.update(duration_s=b-a, positive_interval_s=[a, b],
                       loaded_at_endpoints=[excess(t) > 0 for t in (6., 8.)])
        rows.append(row)
    return dict(axial=axial, transverse=transverse, modes=modes, gap_nm=gap_nm,
                axial_acceleration_upper_m_s2=bound, peak_s=peak, rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--axial", type=int, default=3)
    parser.add_argument("--transverse", type=int, default=1)
    parser.add_argument("--gap-nm", type=float, default=425.08)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
