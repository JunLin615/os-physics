"""Calibrate net transmitted path, then change the exterior optical index."""
import argparse
from copy import deepcopy
import json

from os_physics.identify import solve as fit

if __package__:
    from .window_readout import case as window
else:
    from window_readout import case as window


def case(thickness=True):
    bindings = {"dn_per_K": "thermo", "case/materials/glass/alpha_per_K": "expansion"}
    uniform = window()
    uniform["case"]["parts"]["pane"]["shape"] = [1]*3
    uniform["case"]["thermal"]["fixed_K"] = dict(x=310, hot=310)
    observations = [dict(path="samples/0/path_change_m", value=80e-9, sigma=1e-9)]
    if thickness:
        observations.append(dict(weights={"samples/0/exit_m": 1., "samples/0/entrance_m": -1.},
                                 value=800e-9, sigma=4e-9))
    runs = [dict(model=uniform, bindings=bindings, name="uniform", holdout=False, observations=observations)]
    angle = "readout/total/angle_rad/0"
    other = window()
    other["ambient_index"] = 1.25
    runs.append(dict(model=other, bindings=bindings, name="immersion", holdout=True,
                     observations=[dict(path=angle, value=-19.2e-6, sigma=.2e-6)]))
    forecasts = []
    for order in (1, 2):
        m = deepcopy(other)
        m["ambient_index"] = 1.
        m["case"]["order"] = order
        forecasts.append(dict(model=m, bindings=bindings, name=f"air P{order}", readings=[dict(path=angle)]))
    return dict(source="synthetic window, 1 nm path, 4 nm dilatometry, 0.2 microradian independent errors",
                initial=dict(thermo=-3e-6, expansion=1e-5), slope_scales=dict(thermo=1e-5, expansion=1e-5),
                diagnose_null=True, experiments=runs, forecasts=forecasts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", choices=["path", "both"])
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(case(args.emit == "both")))
    else:
        for thickness in (False, True):
            result = fit(**case(thickness))
            print(json.dumps({k: result[k] for k in ("rank", "estimates", "forecast_covariance",
                                                      "forecasts", "holdout")}))
