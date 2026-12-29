"""Uniformly illuminated synthetic end mirror after cooling."""
import json
from pathlib import Path
import sys

from os_physics import solve

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from benchmarks.enthalpy import combined

    model = dict(combined(), mirrors=dict(heater=500e-9), order=2)
    if "--emit" in sys.argv:
        print(json.dumps(model))
    else:
        for n in (1, 2, 3, 4):
            for part in model["parts"].values():
                part["shape"] = [n]*3
            for order in (1, 2):
                m = solve(dict(model, order=order))["anchors"]["heater"]["mirror"]
                print(json.dumps(dict(n=n, order=order, rms_nm=m["residual_rms_m"]*1e9,
                                      slope_y=m["path_gradient"][1])))
