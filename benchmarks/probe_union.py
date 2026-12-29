"""Synthetic delayed thermometer library under repeated acquisition."""
import json
from pathlib import Path

from os_physics.probe_resets import event_coverage


def case():
    data = json.loads((Path(__file__).resolve().parents[1]/"studies/probe_events.json").read_text())
    del data["training_K"], data["measured_difference_K"]
    data["scenarios"].insert(1, dict(delay_s=.06, resets_s=[3]))
    return dict(data, expected_K=[.1,.1,.5,.3,.4], runs=20000, seed=22)


if __name__ == "__main__":
    print(json.dumps(event_coverage(**case()), indent=2))
