"""Reflect a clipped Gaussian from a thermally curved synthetic plate."""
import argparse
import json

from os_physics import solve


def model(order=12):
    def pin(x,y,axes):
        return dict(part="plate",point_m=[x,y,0],fixed_axes=axes)
    def face(side):
        return dict(part="plate",face=side)
    def beam(x):
        return dict(wavelength_m=500e-9,
                    gaussian=dict(center_m=[x,.005],sigma_m=[.002,.002],order=order))
    return dict(kind="parts",source="synthetic free bow, offset probe beams",frame="bench",
                parts=dict(plate=dict(origin_m=[0,0,0],size_m=[.01,.01,.002],
                                      shape=[2,2,2],material="glass")),
                materials=dict(glass=dict(E_Pa=70e9,nu=.22,alpha_per_K=1e-6)),bonds=[],
                tolerance_m=1e-10,order=2,named_midpoints=True,
                anchors=dict(origin=pin(0,0,[0,1,2]),edge=pin(.01,0,[1,2]),tip=pin(0,.01,[2]),
                             base=face("z-"),full=face("z+"),left=face("z+"),right=face("z+")),
                thermal=dict(conductivity_W_mK=dict(glass=1),reference_K=300,
                             fixed_K=dict(base=300,full=310),observe="full",absorption=None),
                mirrors=dict(full=500e-9,left=beam(.001),right=beam(.009)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit",type=int)
    args = parser.parse_args()
    if args.emit is not None:
        print(json.dumps(model(args.emit)))
    else:
        for n in (4,8,16,32):
            out = solve(model(n))["anchors"]
            print(json.dumps(dict(order=n,through=out["left"]["mirror"]["aperture"]["through_fraction"],
                                  slopes=[out[key]["mirror"]["path_gradient"][0]
                                          for key in ("full","left","right")])))
