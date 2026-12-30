"""Three direct temperature equations with eight independently balanced contact sets."""
import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp


def branches():
    # Work in nm and scaled angle (nm of travel at +10 mm).
    modes = np.array([[1., -1.], [1., 0.], [1., 1.]])
    stiffness = np.diag([.4, .1])
    k = 1e-13/(1/5e12+.02/70e9)
    result = []
    for flags in product((False, True), repeat=3):
        K = k*np.diag(flags)
        pose = np.linalg.solve(stiffness+modes.T@K@modes, modes.T@K)
        overlap = np.eye(3)-modes@pose
        result.append((np.where(flags, 1., -1.)[:, None]*overlap, K@overlap, pose))
    return tuple(np.stack(x) for x in zip(*result))


def reference(cells=8, rtol=1e-8):
    signs, tangents, poses = branches()
    dx = .02/cells
    coeff = 10/dx

    def contact(rise):
        free = 400*rise.mean(axis=1)-2000
        margins = (signs@free).min(axis=1)
        i = margins.argmax()
        if margins[i] < -1e-9:
            raise ArithmeticError("no consistent active set")
        return tangents[i]@free, tangents[i], poses[i]@free

    def rhs(t, y):
        rise = y.reshape(3, cells)
        force, tangent, _ = contact(rise)
        h = 4000+100*force
        flux = (bath-rise[:, -1])/(1/h+.5/coeff)
        rates = np.diff(np.column_stack((np.zeros(3), coeff*np.diff(rise, axis=1), flux)),
                        axis=1)/(1e6*dx)
        # F' = 400 K_active mean(T'), T' = conduction + α T F'/(CA).
        heat = 2e-7*(300+rise)
        fdot = np.linalg.solve(np.eye(3)-400*tangent*heat.mean(axis=1),
                               400*tangent@(flux/20000))
        return (rates+heat*fdot[:, None]).ravel()

    state = np.zeros(3*cells)
    rows = []
    for start, times, bath in ((0., [5.,6.], np.array([20.,15.,12.])),
                               (6., [7.,10.], np.array([-10.,15.,20.]))):
        out = solve_ivp(rhs, (start, times[-1]), state, method="Radau",
                        rtol=rtol, atol=rtol*.001, t_eval=times)
        if not out.success:
            raise RuntimeError(out.message)
        state = out.y[:, -1]
        for t, y in zip(times, out.y.T):
            rise = y.reshape(3, cells)
            force, _, pose = contact(rise)
            rows.append(dict(time_s=t, compression_N=force.tolist(), rotation_rad=pose[1]*1e-7,
                             mean_K=(300+rise.mean(axis=1)).tolist(),
                             right_free_nm=400*rise[2].mean()-2000,
                             right_overlap_nm=400*rise[2].mean()-2000-pose.sum()))
    return rows


def compare(cells, rtol):
    from os_physics import solve
    case = json.loads((Path(__file__).resolve().parents[1]/"examples"/"axial_bank_cycle.json").read_text())
    data = solve(dict(case, cells=cells, rtol=rtol))
    rows = reference(cells, rtol)
    for r, y in zip(rows, data["history"][1:]):
        assert r["time_s"] == y["time_s"]
        r["installed_minus_direct_N"] = (np.array(y["compression_N"])-r["compression_N"]).tolist()
        r["installed_minus_direct_K"] = (np.mean(y["temperature_K"], axis=1)-r["mean_K"]).tolist()
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cells", type=int, default=8)
    p.add_argument("--rtol", type=float, default=1e-8)
    p.add_argument("--compare", action="store_true")
    args = p.parse_args()
    print(json.dumps((compare if args.compare else reference)(args.cells, args.rtol), allow_nan=False))
