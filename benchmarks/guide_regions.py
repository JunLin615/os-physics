"""Propagate distributed trace uncertainty to both contact regions."""
import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

from os_physics.guide_regions import controls, classify
from .guide_relaxation import F, L, W, E, system
from .guide_traction import residual_budget


def regions(report, divisions):
    row = report["pixel"]
    if not row["verified"] or (row["axial"], row["transverse"]) not in ((3, 3), (4, 4)):
        raise ValueError("expected a verified cubic or quartic pixel seed")
    _, data = system(row["n"], row["bias"], row["slope"], row["axial"], row["transverse"])
    result = []
    for trial in report["trials"]:
        u = tuple(map(Q, trial["trace_m"]))
        evidence = residual_budget(row, data, u, report["baseline"]["depth"])
        if json.loads(json.dumps(evidence, default=str)) != {k: trial[k] for k in evidence}:
            raise ValueError("candidate residual replay differs")
        box = controls(data["stiffness_N_m"], evidence["residual_N"], u)
        result.append(dict(count=trial["count"], stable=trial["stable"],
                           faces=[[classify(box, F*L/(E*W**2), n, s) for n in divisions]
                                  for s in (1, -1)]))
    return dict(bias=row["bias"], slope=row["slope"], divisions=divisions, candidates=result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path)
    parser.add_argument("--divisions", nargs="+", type=int, default=[16, 64])
    args = parser.parse_args()
    print(json.dumps([regions(row, args.divisions) for row in json.loads(args.path.read_text())],
                     default=str, allow_nan=False))
