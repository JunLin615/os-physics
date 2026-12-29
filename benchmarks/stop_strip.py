"""A narrow compressed edge missed by the default face quadrature."""
import argparse
import json
from pathlib import Path

from os_physics import solve


def strip(depth, order=2):
    template = json.loads((Path(__file__).parents[1]/"examples/stop.json").read_text())
    template["parts"]["bar"]["shape"] = [1,1,1]
    template["anchors"]["grid"].pop("window_m")
    model = solve(template)["case"]["structure"]
    model["stops"][0].update(normal=[1,0,0],gap_m=9.6e-6,subdivisions=depth)
    model["fixed"] = []
    model["prescribed_m"] = [[3*i+j,v] for i,(_,y,_) in enumerate(model["nodes_m"])
                             for j,v in enumerate([y*.001,0,0])]
    return dict(model,kind="solid",order=order,metadata={"source":"synthetic tilted face"})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit",type=int)
    args = parser.parse_args()
    if args.emit is not None:
        print(json.dumps(strip(args.emit)))
    else:
        for depth in range(5):
            result = solve(strip(depth))["stop_resultants"][0]
            print(json.dumps(dict(depth=depth,**result)))
