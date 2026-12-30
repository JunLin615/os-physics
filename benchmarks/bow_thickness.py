"""Independently change displacement order and thermal thickness order."""
import json
from pathlib import Path

from .bow_transient import transient


def study(p, q):
    case = json.loads((Path(__file__).parents[1]/"examples/guide_bow.json").read_text())
    case["degree"] = p
    frozen = transient(case, feedback=False, thermal_degree=q)
    coupled = transient(case, check=p == 3, thermal_degree=q)
    contrast = [b["mean_change_rad"]-a["mean_change_rad"]
                for a, b in zip(frozen["windows"], coupled["windows"], strict=True)]
    return dict(degree=p, thermal_degree=q, frozen=frozen, coupled=coupled,
                feedback_rad=contrast)


if __name__ == "__main__":
    print(json.dumps([study(p, q) for p in (3, 4, 5) for q in (1, 2, 4, 6)], allow_nan=False))
