"""Attach an independent synthetic bath step to the outlet log."""
from pathlib import Path
import json
from math import exp

case = json.loads((Path(__file__).parents[1]/"studies/calorimetry.json").read_text())
times = [0,.1,.5,1.,2.,3.]
readings = [310.2-10*exp(-t/.5) for t in times]
readings[-1] += .4
case["probe_calibration"] = dict(outlet=dict(source="synthetic 10 K step, shifted last sample",
    times_s=times, readings_K=readings, initial_K=300, final_K=310, sigma_K=.05,
    response_bounds_s=[.01,3], holdout=[5]))
print(json.dumps(case))
