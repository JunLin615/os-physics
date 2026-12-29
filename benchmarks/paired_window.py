"""Paired synthetic material draws for a free and an axially locked window."""
import argparse
from copy import deepcopy
import json

from os_physics.project import run
if __package__:
    from .window_readout import case
else:
    from window_readout import case


def study(correlation):
    if not -1 <= correlation <= 1:
        raise ValueError("use correlation in [-1,1]")
    model = case()
    locked = deepcopy(model)
    locked["case"]["anchors"]["top"]["fixed_axes"] = [2]
    slope = "dn_per_K"
    expansion = "case/materials/glass/alpha_per_K"
    angle = "readout/total/angle_rad/0"
    samples = []
    for i in (-1,1):
        for j in (-1,1):
            probability = (1+i*j*correlation)/4
            if probability:
                samples.append(dict(probability=probability,
                                    values={slope:(-5+3*i)*1e-6, expansion:(20+5*j)*1e-6}))
    return dict(source="synthetic binary material deviations with prescribed correlation",
                model=model, parameters={slope:"1/K",expansion:"1/K"}, readings={angle:"rad"},
                samples=samples, comparison=dict(model=locked,
                    criteria={angle:dict(target=0., limit=50e-6, tie=1e-12)}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", type=float)
    arg = parser.parse_args().emit
    if arg is not None:
        print(json.dumps(study(arg)))
    else:
        for rho in (-1,0,1):
            print(rho, run(study(rho), "ensemble")["comparison"]["effects"])
