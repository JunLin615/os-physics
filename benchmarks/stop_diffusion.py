"""Drive a gapped support with a Dirichlet step and split four force errors."""
import argparse
import json
from pathlib import Path

import numpy as np

from os_physics import solve


def model(cells, steps, bias_K=0., time_s=1.4):
    case = json.loads((Path(__file__).parents[1]/"examples/stop.json").read_text())
    case["parts"]["bar"]["shape"] = [cells,1,1]
    case["anchors"]["grid"].pop("window_m")
    case["thermal"].update(times_s=np.linspace(0,time_s,steps+1).tolist(),initial_K=300,
                           capacity_J_m3K={"metal":1e6},
                           fixed_K={key:[300]+[310+bias_K]*steps for key in ("left","right")})
    return case


def reference(time_s, steps=None, bias_K=0.):
    # Odd sine coefficients of an initially uniform slab deficit, averaged in x.
    wave = np.arange(1,2000,2)*np.pi
    exponent = wave**2*1e-5*time_s/.02**2
    decay = np.exp(-exponent if steps is None else -steps*np.log1p(exponent/steps))
    return (10+bias_K)*(1-np.sum(8*decay/wave**2))


def compression(rise):
    return max(0.,.6*2e-5*.02*rise-1e-6)/(1/5e8+.6**2/3.5e8)


def budget(cells, steps, bias_K=0., time_s=1.4):
    result = solve(model(cells,steps,bias_K,time_s))
    fields = result["fields"]
    stop = result["anchors"]["right"]["stop_resultant"]
    mean = np.average(fields["temperature_K"],weights=fields["capacity_J_K"])-300
    exact = compression(reference(time_s))
    biased = compression(reference(time_s,bias_K=bias_K))
    discrete = compression(reference(time_s,steps,bias_K))
    averaged = compression(mean)
    computed = -stop["normal_force_N"]
    return dict(cells=cells,steps=steps,bias_K=bias_K,time_s=time_s,reference_N=exact,
                predicted_N=computed,boundary_N=biased-exact,time_N=discrete-biased,
                thermal_mesh_N=averaged-discrete,mechanical_remainder_N=computed-averaged,
                mean_rise_K=float(mean),residual_N=fields["structure"]["residual_N"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit",type=int,nargs=2,metavar=("CELLS","STEPS"))
    parser.add_argument("--bias",type=float,default=0.)
    parser.add_argument("--time",type=float,default=1.4)
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(model(*args.emit,args.bias,args.time)))
    else:
        print(json.dumps([budget(n,m,args.bias,args.time)
                          for n,m in [(4,32),(8,32),(16,32),(16,8),(16,128)]]))
