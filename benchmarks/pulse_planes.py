"""Compare ringdown shutter readings to a modal endpoint integral."""
import argparse
import json

import numpy as np

from os_physics import solve
from os_physics.base_response import history, sparse_history
from os_physics.solid_modes import _system
if __package__:
    from .sparse_sweep import cantilever
else:
    from sparse_sweep import cantilever


T = 1 / 1024


def pulse(m, n=1):
    if m < 4 or m % 4:
        raise ValueError("use a multiple of four intervals per ramp")
    model = cantilever((8*n, 2*n, 2*n))
    del model["drive_Hz"]
    t = np.arange(9*m//4+1) * T / m
    base = np.zeros((len(t), 3))
    base[:,2] = np.maximum(0., 1-np.abs(t/T-1))
    x = np.asarray(model["structure"]["nodes_m"])
    ids = []
    for y in (0., .015, .03):
        for u in (0., .03, .06, .09, .12):
            i, = np.flatnonzero(np.max(np.abs(x-[u,y,.02]), axis=1) < 1e-12)
            ids.append(int(i))
    return dict(model, times_s=t.tolist(), base_m_s2=base.tolist(), observe=ids)


def read(model, mean):
    return solve(dict(kind="planes", source=model["source"], frame=model["structure"]["frame"],
                      points_m=np.asarray(model["structure"]["nodes_m"])[model["observe"]].tolist(),
                      displacement_m=mean.tolist(), baseline_m=.09,
                      near=dict(indices=[0,1,5,6,10,11], probe=6),
                      far=dict(indices=[3,4,8,9,13,14], probe=9)))


def modal(model):
    """Integrate the force-free ringdown from its two all-mode endpoint states."""
    case = model.copy()
    ids = case.pop("observe")
    r = history(**case)
    u, v = (np.asarray(r[key]) for key in ("relative_m", "relative_velocity_m_s"))
    first = case["times_s"].index(2*T)
    free, k, mass, _, _ = _system(**case["structure"])
    damping = case["mass_per_s"]*mass + case["stiffness_s"]*k
    du, dv = [(a[-1] - a[first]).ravel()[free] for a in (u,v)]
    mean = np.zeros_like(u[0])
    mean.ravel()[free] = np.linalg.solve(k, -(mass @ dv + damping @ du))/(T/4)
    return read(model, mean[ids]), u[first:, ids]


def average(trace):
    return ((trace[:-1] + trace[1:])/2).mean(axis=0)


def study():
    for n, steps in ((1,(4,8,16,32,64)), (2,(32,64,128)), (3,(64,128))):
        if n <= 2:
            fine = max(steps)
            reference, samples = modal(pulse(fine,n))
        for m in steps:
            model = pulse(m,n)
            r = sparse_history(**model)
            u = np.asarray(r["relative_m"])[2*m:]
            measurement = read(model, average(u))
            row = dict(mesh=n, intervals=m, dt_s=T/m, free=r["free_dofs"],
                       worst_balance_J=max(map(abs,r["imbalance_J"])),
                       worst_residual_N=max(r["max_residual_N"]),
                       end_rad=read(model,u[-1])["reading_rad"])
            for name in ("common_rad","local_rad","residual_rad","reading_rad"):
                row[name] = measurement[name]
            if n <= 2:
                sampled = read(model, average(samples[::fine//m]))["reading_rad"]
                row.update(reference_rad=reference["reading_rad"],
                           newmark_rad=row["reading_rad"]-sampled,
                           sampling_rad=sampled-reference["reading_rad"])
            yield row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", type=int, help="intervals per ramp for coarse mesh history")
    args = parser.parse_args()
    if args.emit is not None:
        print(json.dumps(pulse(args.emit)))
    else:
        for result in study():
            print(json.dumps(result, allow_nan=False), flush=True)
