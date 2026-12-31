"""Implicit standing-wave heating in a plane stack on a thermal network."""
import math

import numpy as np

from . import etalon, film, thermal


def _finite(x, label):
    if type(x) not in (float,int) or not math.isfinite(x):
        raise ValueError(f"expected finite {label}")
    return x


def solve(*, optics, network, coupling, reference_K, steps, tolerance_K,
          max_iterations, relaxation=1., laminate=None):
    """Recompute layer absorption at each trial temperature from the same incident packet."""
    if (not steps or not coupling or len(coupling)!=len(optics["layers"])
            or _finite(reference_K,"reference_K")<=0 or _finite(tolerance_K,"tolerance_K")<=0
            or type(max_iterations) is not int or max_iterations<1
            or not 0<_finite(relaxation,"relaxation")<=1):
        raise ValueError("check steps, coupling, temperatures and iteration controls")
    if set(network)-{"initial_K","capacity_J_K","links","convection","radiation","power_W"}:
        raise ValueError("use a transient network with constant background loading")
    T = np.array(network["initial_K"],float)
    if T.ndim!=1 or not np.isfinite(T).all() or np.any(T<=0):
        raise ValueError("give positive node temperatures")
    background = np.asarray(network.get("power_W",np.zeros_like(T)),float)
    if background.shape!=T.shape:
        raise ValueError("give one background power per node")
    ids = []
    for link in coupling:
        i = link["node"]
        if type(i) is not int or not 0<=i<len(T) or set(link)-{"node","dn_per_K","dk_per_K"}:
            raise ValueError("use valid thermal node indices and optical slopes")
        ids.append(i)
    if laminate is not None and (set(laminate)!={"layers","radius_m"}
            or len(laminate["layers"])!=len(ids) or any(
                set(a)-{"E_Pa","nu","alpha_per_K","intrinsic_Pa"} for a in laminate["layers"])):
        raise ValueError("give mechanical properties per optical layer and a radius")

    history = []
    time = 0.
    for step in steps:
        dt = _finite(step["dt_s"],"dt_s")
        scale = _finite(step.get("power_factor",1.),"power_factor")
        if set(step)-{"dt_s","power_factor"} or scale<0 or not time<time+dt<math.inf:
            raise ValueError("give increasing times and nonnegative power factors")
        guess = T.copy()
        for iteration in range(1,max_iterations+1):
            layers = []
            for layer,link,i in zip(optics["layers"],coupling,ids):
                delta = float(guess[i]-reference_K)
                layers.append(dict(layer,
                    n=layer["n"]+_finite(link.get("dn_per_K",0),"dn_per_K")*delta,
                    k=layer.get("k",0.)+_finite(link.get("dk_per_K",0),"dk_per_K")*delta))
            wave = etalon.solve(**dict(optics,layers=layers))
            heat = [scale*layer["absorbed_W"] for layer in wave["layers"]]
            power = background.copy()
            np.add.at(power,ids,heat)
            result = thermal.solve(**dict(network,initial_K=T.tolist(),times_s=[0.,dt],
                                            power_W=power.tolist()))
            updated = np.array(result["temperature_K"])
            if np.any(updated<=0) or not np.isfinite(updated).all():
                raise ValueError("invalid thermal state")
            error = float(np.max(abs(updated-guess)))
            if error<=tolerance_K:
                break
            guess += relaxation*(updated-guess)
        else:
            raise ValueError(f"unresolved optical heating in step {len(history)}, mismatch {error} K")
        T = updated
        time += dt
        powers = {k:scale*wave[k] for k in ("incident_W","reflected_W","transmitted_W",
                                             "absorbed_W","imbalance_W")}
        row = dict(time_s=time,temperature_K=T.tolist(),trial_K=guess.tolist(),
                   mismatch_K=error,iterations=iteration,layer_W=heat,layers=layers,
                   reflection=wave["reflection"],transmission=wave["transmission"],
                   thermal=result,**powers)
        if laminate is not None:
            data = [dict(m,thickness_m=a["thickness_m"],delta_K=float(T[i]-reference_K))
                    for a,m,i in zip(layers,laminate["layers"],ids)]
            row["film"] = film.solve(data,laminate["radius_m"])
        history.append(row)
    return dict(source=optics["source"],steps=history,temperature_K=T.tolist(),
                absorbed_J=math.fsum(row["absorbed_W"]*step["dt_s"]
                                     for row,step in zip(history,steps)),
                final_unit_response=wave)
