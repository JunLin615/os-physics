"""Contrast shutter timing and bandwidth on two faces of a heated cube."""
import json
from benchmarks.solid_readings import case


def request():
    data = case()
    data["gauges"]["side"].update(window_s=[0., .5], readout=dict(tau_s=.25))
    data["gauges"]["top"].update(window_s=[.5, 1.], readout=dict(tau_s=.1))
    data["pairs"] = dict(height=dict(reference="side", sensor="top"))
    return data


if __name__ == "__main__":
    print(json.dumps(request(), allow_nan=False))
