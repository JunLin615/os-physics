"""Placement offsets masquerading as shear under a thermal gradient."""
import json
from pathlib import Path
from os_physics import solve


def case(offset):
    model = json.loads((Path(__file__).parents[1]/"examples/gauge.json").read_text())
    del model["anchors"]["grid"]["window_m"]
    del model["anchors"]["right"]["fixed_axes"]
    del model["anchors"]["left"]["fixed_axes"]
    model["anchors"]["pin"] = dict(part="bar",point_m=[0,0,0], fixed_axes=[0])
    model["thermal"]["fixed_K"] = dict(left=300,right=320)
    for name,gauge in model["strain_gauges"].items():
        x = .01+offset if name=="diagonal" else .01
        gauge["footprint"] = dict(center_m=[x,.005,.01],length_m=.006,width_m=.002)
    return model


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", type=float)
    arg = parser.parse_args().emit
    if arg is not None:
        print(json.dumps(case(arg)))
    else:
        for dx in (-.001,0,.001):
            readings = solve(case(dx))["fields"]["structure"]["strain_gauges"]
            a,b,c = (readings[key]["strain"] for key in ("axial","diagonal","lateral"))
            print(dx, dict(apparent_shear=2*b-a-c))
