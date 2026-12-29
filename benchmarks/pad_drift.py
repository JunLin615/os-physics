"""Local information in independently loaded, uniformly heated signed pad tests."""
import json

import numpy as np

from os_physics import solve
from .pad_inference import case


# Parameters, their nominal values, and increments used to define the SVD metric.
NAMES = ("rest_um", "pad_GN_m", "modulus_GPa", "slope_GPa_K", "ppm_K",
         "force_zero_N", "drift_N_K", "datum_nm", "temperature_gain")
POINT = np.array([-.4, .5, 70., -.14, 20., 12., .8, 12., 1.02])
SCALE = np.array([.1, .1, 10., .1, 2., 5., .5, 10., .01])
CHECK = (-6., -150., .8)


def readings(p, run):
    """Normal reaction N, indicated force N, end motion nm and indicated motion nm."""
    rest, k, e, slope, alpha, zero, drift, datum, gain = p
    rise, load, nx = run
    t = gain*rise
    # Compliance nm/N. Area 100 mm², length 20 mm.
    c = 200/(e+slope*t)
    free = 20*alpha*t+c*load
    reaction = (1000*rest-nx*free)/(1/k+nx**2*c)
    motion = free+c*nx*reaction
    return np.array([reaction, reaction+zero+drift*t, motion, motion+datum])


def tetra(p, run):
    """Independent 3-D assembly solve, uniform end traction and constrained y."""
    rest, k, e, slope, alpha, zero, drift, datum, gain = p
    rise, load, nx = run
    t = gain*rise
    model = case()["experiments"][0]["model"]
    model["fixed_K"] = dict.fromkeys(model["fixed_K"], 300+t)
    structure = model["structure"]
    material = structure["materials"][0]
    material["E_Pa"] = (e+slope*t)*1e9
    material["principal_expansion"]["alpha_per_K"][0] = alpha*1e-6
    pad = structure["stops"][0]
    pad.update(normal=[nx, (1-nx**2)**.5, 0], stiffness_N_m3=float(k*1e13), rest_m=float(rest*1e-6))
    structure["tractions"] = [[face, [load*1e4, 0., 0.]] for face in pad["faces"]]
    result = solve(model)["structure"]
    force = result["stop_resultants"][0]["normal_force_N"]
    motion = result["displacement_m"][1][0]*1e9
    return np.array([force, force+zero+drift*t, motion, motion+datum])


def sensitivity(func, p):
    return np.column_stack([func(p+1j*1e-20*d).imag/1e-20 for d in np.diag(SCALE)])


def design(runs, *, reference=False, thermometer=False, p=POINT, check=CHECK):
    """Unit independent sigma in N and nm. Optional 2 nm datum and 0.05 K at +10 K."""
    runs = list(runs)
    if not runs or any(not np.isfinite([t, f, n]).all() or abs(n)>1 or
                       p[2]+p[3]*p[8]*t <= 0 for t, f, n in runs+[check]):
        raise ValueError("finite runs, physical direction cosines and positive modulus required")
    if not np.isfinite(p).all() or p[1] <= 0 or p[8] <= 0:
        raise ValueError("finite parameters, positive stiffness and temperature gain required")

    def observations(x):
        rows = [v for r in runs for v in readings(x, r)[1::2]]
        if reference:
            rows.append(x[7]/2)
        if thermometer:
            rows.append(x[8]*10/.05)
        return np.array(rows)

    jac = sensitivity(observations, p)
    _, s, vt = np.linalg.svd(jac, full_matrices=True)
    rank = int(np.sum(s > max(jac.shape)*s[0]*np.finfo(float).eps))
    response = sensitivity(lambda x: readings(x, check), p)
    row = dict(rank=rank, singular=s.tolist(), null_directions=vt[rank:].tolist(),
               unresolved_projection=np.linalg.norm(response @ vt[rank:].T, axis=1).tolist())
    if rank == len(NAMES):
        factor = vt.T/s
        row.update(local_std=dict(zip(NAMES, SCALE*np.linalg.norm(factor, axis=1))),
                   prediction_std=np.linalg.norm(response @ factor, axis=1).tolist())
    return row


def layouts():
    warm = [(t, 0., .6) for t in (0., 3., 6., 9., 12.)]
    loaded = warm+[(t, 100., .6) for t in (0., 12.)]
    angled = loaded+[(t, 0., .4) for t in (3., 9.)]
    return dict(warm=warm, loaded=loaded, angled=angled)


def study():
    cases = layouts()
    errors = [abs(tetra(POINT, r)-readings(POINT, r)) for r in cases["angled"]+[CHECK]]
    yield dict(parameters=NAMES, increments=SCALE.tolist(), check=CHECK,
               max_difference=np.max(errors, axis=0).tolist())
    for name, runs in cases.items():
        for reference, thermometer in [(False, False), (True, False), (False, True), (True, True)]:
            yield dict(layout=name, reference=reference, thermometer=thermometer,
                       **design(runs, reference=reference, thermometer=thermometer))


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
