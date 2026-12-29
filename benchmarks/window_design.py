"""Compare proposed measurements before buying an independent thickness reading."""
import json
import sys

from os_physics.identify import solve

if __package__:
    from .window_fit import case as calibration
else:
    from window_fit import case as calibration


def case():
    data = calibration(False)
    uniform, immersed = data["experiments"]
    data["experiments"] = [uniform]
    data["forecasts"] = [
        dict(name="verification", model=immersed["model"], bindings=immersed["bindings"],
             readings=[dict(path="readout/total/angle_rad/0")]),
        dict(name="coupon", model=uniform["model"], bindings=uniform["bindings"],
             readings=[dict(path="samples/0/path_change_m"),
                       dict(weights={"samples/0/exit_m": 1., "samples/0/entrance_m": -1.})])]
    data["designs"] = [
        dict(name="repeat", rows=[dict(index=1, sigma=1e-9)]),
        dict(name="thickness", rows=[dict(index=2, sigma=4e-9)]),
        dict(name="pair", rows=[dict(index=2, sigma=4e-9)]*2),
        dict(name="correlated", rows=[dict(index=2, sigma=4e-9)]*2,
             correlation=[[1., .9], [.9, 1.]])]
    return data


if __name__ == "__main__":
    if "--emit" in sys.argv:
        print(json.dumps(case()))
    else:
        for name, design in solve(**case())["designs"].items():
            cov = design["forecast_covariance"]
            print(name, design["rank"], None if cov is None else 1e9*cov[0][0]**.5)
