"""Voltage drive on a synthetic strip with temperature-dependent resistance."""
import json
from pathlib import Path


def study():
    case = json.loads((Path(__file__).parents[1]/"examples/heater.json").read_text())
    return dict(case=case, heater="trace", reference_K=300, range_K=[280, 350],
                coefficient_per_K={"film": .004}, relaxation=1.)


if __name__ == "__main__":
    print(json.dumps(study()))
