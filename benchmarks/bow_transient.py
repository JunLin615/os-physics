"""Switch the tangential foundations under an initially steady thermal bow."""
import json
from pathlib import Path

from os_physics import solve as static
from os_physics._bow_switch import matrices, transient


def compare(degree):
    case = json.loads((Path(__file__).parents[1]/"examples/guide_bow.json").read_text())
    case["degree"] = degree
    changed = dict(case, tangent_N_m3=case["tangent_N_m3"][::-1])
    return dict(degree=degree, before_trial_rad=static(case)["trial_rad"],
                after_trial_rad=static(changed)["trial_rad"],
                unchanged=transient(case, swap=False),
                frozen=transient(case, feedback=False, check=degree==3),
                coupled=transient(case, check=degree==3))


if __name__ == "__main__":
    print(json.dumps([compare(p) for p in (3, 4)], indent=2, allow_nan=False))
