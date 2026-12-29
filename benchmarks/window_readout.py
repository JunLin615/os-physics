"""Thermo-optic and thickness cancellation on a freely expanding synthetic window."""
import argparse
import json
from pathlib import Path
from os_physics import solve


def case():
    request = json.loads((Path(__file__).parents[1]/"examples/transmission.json").read_text())
    request.update(xy_m=[[x*.001,y*.001] for x in (1,4,8) for y in (2,5,9)],
                   weights=[1,2,1,2,6,2,1,2,1], dn_per_K=-8e-6)
    plate = request["case"]
    anchors = plate["anchors"]
    del anchors["x"]["fixed_axes"]
    anchors["pin"] = dict(part="pane",point_m=[0,0,0],fixed_axes=[0])
    anchors["hot"] = dict(part="pane",face="x+")
    plate["thermal"]["fixed_K"] = dict(x=300,hot=320)
    return request


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    request = case()
    if args.emit:
        print(json.dumps(request))
    else:
        for order in (1,2):
            request["case"]["order"] = order
            print(order, solve(request)["readout"]["total"])
