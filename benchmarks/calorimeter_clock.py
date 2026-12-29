"""Synthetic independent clock corrections with a common calibrated drift."""
import json
from pathlib import Path

case = json.loads((Path(__file__).parents[1]/"studies/calorimetry.json").read_text())
case.pop("model")
case["times_s"] = [.1,1,1.9]
case["outlet"]["response_s"] = .5
case["clock_study"] = dict(source="synthetic offset and drift, no clock measurements",
    samples=[dict(probability=p,clocks={
        "rate":dict(drift_ppm=d,pivot_s=1),
        "outlet":dict(offset_s=offset,drift_ppm=d,pivot_s=1)})
        for p,offset,d in ((.25,-.05,-100),(.5,0,0),(.25,.05,100))])
print(json.dumps(case))
