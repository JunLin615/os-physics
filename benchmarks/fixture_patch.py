"""Compare area-matched steady thermal laws for the finite plate fixture."""
import argparse
import json

import numpy as np

from os_physics.project import run

if __package__:
    from .finite_fixture import case as fixture
else:
    from finite_fixture import case as fixture


def case(local=True, gap_nm=17.23, slope=25000., bath_K=299., depth=1, layers=1):
    plate = fixture(gap_nm=gap_nm,layers=layers)
    info = plate["metadata"]
    body = plate["structure"]
    coords = body["nodes_m"]
    def point(index, axes):
        return dict(part="plate",point_m=coords[index],fixed_axes=axes)
    a,b = info["horizontal_datums"]
    i,j = info["probes"]
    anchors = dict(a=point(a,[0,1]), b=point(b,[1]), left=point(i,[]), right=point(j,[]),
                   top=dict(part="plate",face="z+"),
                   sink=dict(part="plate",face="z-",window_m=[[0,0,0],[.018,.008,0]]))
    for name,patch,stop in zip(("pad1","pad2","pad3","shoe"),info["patches"],body["stops"]):
        x,y,X,Y = patch["bounds_mm"]
        law = {k:v for k,v in stop.items() if k!="faces"}
        if name=="shoe":
            law.update(subdivisions=depth)
        anchors[name] = dict(part="plate",face="z-",window_m=[[x*.001,y*.001,0],[X*.001,Y*.001,0]],stop=law)
    model = dict(kind="parts",frame="bench",source="Synthetic finite fixture, matched background",
                 parts=dict(plate=dict(shape=[10,2,layers],size_m=[.02,.008,.004],origin_m=[0,0,0],material="metal")),
                 materials=dict(metal=body["materials"][0]),bonds=[],anchors=anchors,tolerance_m=1e-10,order=2,
                 thermal=dict(conductivity_W_mK=dict(metal=100.),reference_K=300.,observe="top",
                              absorption=None,fixed_K=dict(top=300.1),
                              thermal_baths=dict(sink=dict(h_W_m2K=2500.,bath_K=bath_K))))
    area = info["patches"][-1]["area_m2"]
    request = dict(model=model,anchor="shoe",source="Synthetic matched slopes over full stop area",
                   bath_K=bath_K,background_W_m2K=2500.)
    if local:
        request.update(slope_W_m2K_Pa=slope*area,relaxation=1.,tolerance_Pa=.001)
    else:
        request.update(slope_W_m2K_N=slope,bracket_N=[0,.3],tolerance_N=1e-9)
    return request


def summarize(local=True, **kwargs):
    request = case(local,**kwargs)
    data = run(request,"stop_patch" if local else "stop_bath")
    anchors = data["result"]["anchors"]
    shoe = anchors["shoe"]
    area = shoe["area_m2"]
    r = shoe["stop_resultant"]
    force = -r["normal_force_N"]
    conductance = (data["conductance_W_K"] if local else data["h_W_m2K"]*area)
    matched = (request["background_W_m2K"]+kwargs.get("slope",25000.)*force)*area
    def height(key):
        return anchors[key]["mean_displacement_m"][2]
    return dict(tilt_rad=(height("left")-height("right"))/.008, compression_N=force,
                coverage=r["active_area_m2"]/area, coverage_range=(np.asarray(r["active_area_range_m2"])/area).tolist(),
                shoe_W=data["heat_W"], total_W=data["heat_W"]+data["result"]["fields"]["thermal_baths"][0]["heat_W"],
                conductance_W_K=conductance, mismatch_W_K=conductance-matched,
                uniform_at_same_field_W=conductance*(shoe["mean_temperature_K"]-request["bath_K"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--uniform", action="store_true")
    parser.add_argument("--gap-nm", type=float, default=17.23)
    parser.add_argument("--bath-K", type=float, default=299.)
    parser.add_argument("--slope", type=float, default=25000.)
    parser.add_argument("--depth", type=int, default=1)
    parser.add_argument("--layers", type=int, default=1)
    parser.add_argument("--emit", action="store_true")
    args = vars(parser.parse_args())
    emit = args.pop("emit")
    args["local"] = not args.pop("uniform")
    print(json.dumps(case(**args) if emit else summarize(**args),allow_nan=False))
