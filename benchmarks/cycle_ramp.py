"""Separate boundary interpolation, time integration and spatial lag on a free mirror."""
import argparse
import json
from pathlib import Path

import numpy as np

from scipy.linalg import eigh
from os_physics import assembly, mirror, solve

ROOT = Path(__file__).resolve().parents[1]


def load():
    return json.loads((ROOT/"examples/mirror_cycle.json").read_text())


def schedule(c, n, mode):
    """Resample a Dirichlet history, preserving all original knots."""
    if type(n) is not int or n <= 0 or mode not in ("ramp","step"):
        raise ValueError("choose positive subdivisions and ramp or step")
    t = c["thermal"]
    knots = t["times_s"]
    times = np.concatenate([np.linspace(a,b,n,endpoint=False) for a,b in zip(knots,knots[1:])]
                           + [knots[-1:]])
    for key, values in t["fixed_K"].items():
        if isinstance(values,list):
            if mode == "ramp":
                data = np.interp(times,knots,values)
            else:
                data = np.r_[values[0],np.repeat(values[1:],n)]
            t["fixed_K"][key] = data.tolist()
    t.update(times_s=times.tolist(),snapshot_indices=[i*n for i in range(len(knots))])
    return c


def exact(mode, modes=2048, fraction=1.):
    """Mixed Dirichlet/insulated 1D eigenfunctions sin((m+1/2) pi x/L)."""
    c = load()
    t = c["thermal"]
    L = c["parts"]["mirror"]["size_m"][0]
    alpha = t["conductivity_W_mK"]["A"]/t["capacity_J_m3K"]["A"]
    wave = (np.arange(modes)+.5)*np.pi
    rate = alpha*(wave/L)**2
    uniform = 2/wave
    coeff = np.zeros_like(wave)
    bath = t["fixed_K"]["bath"]
    for dt,change in zip(np.diff(t["times_s"]),np.diff(bath)):
        # Relative to the driven temperature, a jump shifts all modes
        # before propagation. A linear ramp forces them continuously.
        decay = np.exp(-rate*dt)
        kernel = decay if mode == "step" else -np.expm1(-rate*dt)/(rate*dt)
        coeff = coeff*decay-change*uniform*kernel
    return bath[-1]+np.sin(np.multiply.outer(fraction, wave)) @ coeff


def discrete(r, mode):
    """Exact time integration on the same lumped mesh. Keep mechanics fixed."""
    model = r["case"]
    s = model["structure"]
    x = np.asarray(s["nodes_m"])
    cells = np.asarray(s["tetrahedra"])
    H, _, cap = assembly._conduction(x,cells,s["material_ids"],np.asarray(model["conductivity_W_mK"]),
                                     model["times_s"], model["capacity_J_m3K"])
    free = x[:,0] > 0
    rate, basis = eigh(H[free][:,free].toarray(),np.diag(cap[free]))
    uniform = basis.T @ cap[free]
    t = load()["thermal"]
    bath = t["fixed_K"]["bath"]
    coeff = np.zeros_like(rate)
    for dt,change in zip(np.diff(t["times_s"]),np.diff(bath)):
        decay = np.exp(-rate*dt)
        kernel = decay if mode == "step" else -np.expm1(-rate*dt)/(rate*dt)
        coeff = coeff*decay-change*uniform*kernel
    temp = np.full(len(x),float(bath[-1]))
    temp[free] += basis @ coeff
    state = solve(dict(s, kind="solid",delta_K=(temp-model["reference_K"]).tolist()))
    ids = r["anchors"]["end"]["triangles"]
    face = mirror.evaluate(x,ids,state,"x+",5e-7)
    # All end triangles of this regular brick mesh have identical area.
    return float(temp[ids].mean()),1e6*face["path_gradient"][1]


def compare(n,mode):
    r = solve(schedule(load(),n,mode))
    end = r["anchors"]["end"]
    ref = exact(mode)
    mesh_temp, mesh_y = discrete(r,mode)
    return dict(mode=mode, subdivisions=n, exact_end_K=ref,
                space_error_K=mesh_temp-ref, time_error_K=end["mean_temperature_K"]-mesh_temp,
                continuous_time_y_ppm=mesh_y,
                y_ppm=1e6*end["mirror"]["path_gradient"][1],
                max_imbalance_J=max(abs(i["imbalance_J"]) for i in r["fields"]["intervals"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit",choices=["ramp","step"])
    parser.add_argument("--n",type=int,default=64)
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(schedule(load(),args.n,args.emit)))
    else:
        for mode in ("step","ramp"):
            for n in (1,8,args.n):
                print(json.dumps(compare(n,mode)))
