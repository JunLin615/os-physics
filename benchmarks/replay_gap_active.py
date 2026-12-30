"""Keep active quadrature indices through the last rounded Newton update."""
import argparse
import json
from unittest.mock import patch

from benchmarks.replay_gap_uniform import experiment
from os_physics import _stops


def audit(offset):
    histories = []

    def track(*args, **kwargs):
        histories.append([])
        return original(*args, **kwargs, history=histories[-1])

    original = _stops.equilibrium
    with patch.object(_stops, "equilibrium", track):
        result = experiment(offset)
    native, uniform = histories
    for name, history in (("native", native), ("uniform", uniform)):
        row = result[name]
        row["history"] = history
        row["different_iterations"] = [h["iteration"] for h in history if h["predicted"] != h["actual"]]
        row["accepted_set_changed"] = (history[-1]["predicted"] != history[-1]["actual"]
                                       if history[-1]["accepted"] else None)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offsets", type=int, nargs="+", default=[21, 23, 25, 29, 30])
    for offset in parser.parse_args().offsets:
        print(json.dumps(audit(offset), allow_nan=False))
