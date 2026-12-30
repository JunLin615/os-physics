"""Check whether another thermal-overlay witness lies outside the local peak box."""
import argparse
import json
from pathlib import Path
import platform

import numpy as np
import scipy

from os_physics import solve
from os_physics.project import loads


def sample(case):
    def emit(data):
        result = solve(data)["mechanics"]["stress_extrema"]["cells"]
        return [dict(principal_min=r["principal_min"],principal_max=r["principal_max"],
                     strain={k:r["von_mises_max"][k] for k in ("point_m","value_Pa","near_peak")},
                     tensor=r["von_mises_max"]["tensor_peak"]) for r in result]
    return dict(case=case,python=platform.python_version(),numpy=np.__version__,
                scipy=scipy.__version__,ties=emit(dict(case,peak_band_Pa=0)),
                band=emit(dict(case,peak_band_Pa=1e-6)))


def compare(local,other):
    if local["case"] != other["case"]:
        raise ValueError("peak comparisons require the same input")
    result = {}
    for i,(ties,band,row) in enumerate(zip(local["ties"],local["band"],other["ties"],strict=True)):
        for name,witness in ties.items():
            summary = result.setdefault(name,dict(changed=[],outside_ties=[],outside_band=[]))
            point = row[name]["point_m"]
            if point != witness["point_m"]:
                summary["changed"].append(i)
            for key,record in (("outside_ties",ties),("outside_band",band)):
                bounds = record[name]["near_peak"]["point_outer_m"]
                if not all(a <= x <= b for x,(a,b) in zip(point,bounds,strict=True)):
                    summary[key].append(i)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reports",nargs="*",type=Path)
    args = parser.parse_args()
    if args.reports:
        data = [loads(p.read_text(encoding="utf8")) for p in args.reports]
        output = [dict(local=i,other=j,checks=compare(a,b))
                  for i,a in enumerate(data) for j,b in enumerate(data) if i != j]
    else:
        path = Path(__file__).resolve().parents[1]/"examples/thermal_solid.json"
        output = sample(loads(path.read_text(encoding="utf8")))
    print(json.dumps(output,allow_nan=False))
