"""Separate two bath conductances and two foundation stiffnesses on a confined slab."""
import argparse
import json
import math

import numpy as np
from scipy.optimize import brentq

if __package__:
    from .bath_slab import slab
else:
    from bath_slab import slab


def temperature(baths, time=None, h=(24000., 12000.), terms=16):
    """1 mm slab step from 300 K. Bottom, top and volume mean in K."""
    if time is not None and time <= 0:
        raise ValueError("evaluate the step at positive time")
    a, b = (x*.001/6 for x in h)
    slope = (baths[1]-baths[0])/(1+1/a+1/b)
    base = baths[0]+slope/a
    result = np.array([base, base+slope, base+slope/2])
    if time is not None:
        # x=z/L. Modes cos(mu*x - phase) enforce Robin conditions at both ends.
        for j in range(terms):
            def residual(m):
                return m-j*math.pi-math.atan2(a, m)-math.atan2(b, m)

            mu = brentq(residual, j*math.pi, (j+1)*math.pi)
            left = -math.atan2(a, mu)
            right = mu+left
            integral = (math.sin(right)-math.sin(left))/mu
            first = math.sin(right)/mu+(math.cos(right)-math.cos(left))/mu**2
            norm = .5+(math.sin(2*right)-math.sin(2*left))/(4*mu)
            amplitude = ((300-base)*integral-slope*first)/norm
            result += amplitude*math.exp(-mu**2*time/.4)*np.array(
                [math.cos(left), math.cos(right), integral])
    return result


def readings(temps, load=0):
    # Both transverse strains vanish. Tensile stress is positive.
    free = .001*2e-5*(1+.25)/(1-.25)*(temps[2]-300)
    stress = (load/5e12-free)/(.001/84e9+1/2e12+1/5e12)
    return [float(temps[0]), float(temps[1]), float(stress/2e12), float((load-stress)/5e12)]


def experiment(n, name, steps=0, load=0):
    model = slab(n, max(1, steps*2))
    solid = model["structure"]
    solid["materials"][0]["nu"] = .25
    solid["fixed"] = [3*i+c for i in range(len(solid["nodes_m"])) for c in (0,1)]
    solid["tractions"] = [[face, [0,0,load]] for face in solid["foundations"][1]["faces"]]
    baths = (298., 308.) if steps else (307., 301.)
    for i, bath in enumerate(model["thermal_baths"]):
        bath["h_W_m2K"] = (24000.,12000.)[i]
        bath["bath_K"] = [baths[i]]*steps+[300.]*steps if steps else baths[i]
    if steps:
        temps = 300+temperature(baths, .1)-temperature(baths, .05)
    else:
        for key in ("times_s", "capacity_J_m3K", "initial_K"):
            del model[key]
        temps = temperature(baths)
    paths = [f"thermal_baths/{i}/mean_temperature_K" for i in (0,1)]
    paths += [f"structure/foundation_resultants/{i}/mean_displacement_m/2" for i in (0,1)]
    rows = [dict(path=p, value=v, sigma=s) for p,v,s in
            zip(paths, readings(temps, load), (.005,.005,1e-10,1e-10))]
    bindings = {f"thermal_baths/{i}/h_W_m2K":f"h{i}" for i in (0,1)}
    bindings.update({f"structure/foundations/{i}/normal_N_m3":f"k{i}" for i in (0,1)})
    return dict(name=name, model=model, holdout=bool(steps), observations=rows, bindings=bindings)


def case(n=2, steps=8, coverage="both"):
    if steps < 1 or coverage not in ("both", "bottom", "loaded"):
        raise ValueError("use positive steps and both, bottom or loaded coverage")
    warm = experiment(n, "warm")
    runs = [warm]
    if coverage != "both":
        warm["observations"].pop()
    if coverage == "loaded":
        loaded = experiment(n, "loaded", load=100000.)
        loaded["observations"] = [loaded["observations"][2]]
        runs.append(loaded)
    runs.append(experiment(n, "pulse", steps))
    return dict(source="Synthetic Robin series and confined strain, assigned errors, no noise",
                initial=dict(h0=20000., h1=15000., k0=2.2e12, k1=4.8e12),
                experiments=runs, diagnose_null=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--layers", type=int, default=2)
    parser.add_argument("--steps", type=int, default=8)
    parser.add_argument("--coverage", choices=("both","bottom","loaded"), default="both")
    args = parser.parse_args()
    print(json.dumps(case(args.layers, args.steps, args.coverage), allow_nan=False))
