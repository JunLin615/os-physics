"""Off-center Gaussian incident power on a synthetic window."""
import argparse
import json
from os_physics import solve
if __package__:
    from .window_readout import case
else:
    from window_readout import case


def window(order):
    data = case()
    del data["weights"]
    data.update(xy_m=None, gaussian=dict(order=order, center_m=[.009,.005],
                                         sigma_m=[.002,.001]))
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", type=int)
    order = parser.parse_args().emit
    if order is not None:
        print(json.dumps(window(order)))
    else:
        for n in (2,4,8,16):
            out = solve(window(n))
            footprint = out["aperture"]
            print(n,dict(through=footprint["through_fraction"],
                         centroid_error_m=footprint["centroid_error_m"][0],
                         piston_m=out["readout"]["total"]["piston_m"],
                         angle_rad=out["readout"]["total"]["angle_rad"][0]))
