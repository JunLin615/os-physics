"""Cross-tabulate material offset and heat-source flags on fixed rocking paths."""
import argparse
from collections import Counter
import json

import numpy as np

from os_physics.pair_work import solve
from .shoe_partner_common_heat import stripes


def study(rows, bins=8, strip_order=6, limit=1e-5, *, disk_storage=False):
    yz = np.array(rows[0]["yz_m"])
    shoe, plate = [np.array([r["partner"][k] for r in rows])
                   for k in ("shoe_xyz_m", "platen_xyz_m")]
    state = rows[-1]["partner"]
    if (len(rows) not in (3, 5) or 2*bins % (len(rows)-1)
            or any(any(r[k] != rows[0][k] for k in ("mu", "yz_m", "local_faces"))
                   or any(r["partner"][k] != state[k] for k in ("kn_Pa_m", "kt_Pa_m"))
                   for r in rows)):
        raise ValueError("expected fixed chart and law with integral bins per leg")
    legs = []
    for j in range(1, len(rows)):
        total = Counter()
        bounds = np.zeros(2)
        groups = Counter()
        checks = Counter()
        for face, N, area in stripes(rows[0], strip_order, (1e-5, 2e-5, 3e-5)):
            r = solve(platen_reference_yz_m=yz.tolist(), faces=rows[0]["local_faces"],
                      platen_xyz_m=plate[:j+1].tolist(), point_xyz_m=(N @ shoe[:j+1, face]).tolist(),
                      point_reference_yz_m=(N @ yz[face]).tolist(), kn_Pa_m=state["kn_Pa_m"],
                      kt_Pa_m=state["kt_Pa_m"], mu=rows[-1]["mu"], pair_limit_m=limit,
                      reentry=state["resident"]["reentry"], disk_storage=disk_storage, bins=4*bins//(len(rows)-1))
            if disk_storage:
                total["storage_changes"] += sum(p["leg"] == j-1 for p in r["storage_changes"])
            total.update({key: r[key] for key in ("over_capacity", "missing", "full_span_over")})
            total["work_J"] += area*r["work_J_m2"]
            total["trace_J"] += area*r["trace_loss_J_m2"]
            bounds += area*np.array(r["above_J_m2"])
            for group in r["bins"]:
                for p in group["pieces"]:
                    total["pieces"] += 1
                    checks[p["stroke_check"]["status"]+("_over" if p["over_capacity"] else "_other")] += 1
                    key = p["loaded_offset"]+("_over" if p["full_span_over"] else "_within")
                    groups[key] += area*p["work_J_m2"]
        legs.append(dict(total, above_J=bounds.tolist(), by_full_span_J=dict(groups), checks=dict(checks)))
    return dict(limit_m=limit, legs=legs, pair_flags=[r.get("pair_exceeded") for r in rows])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path")
    parser.add_argument("--bins", type=int, default=8)
    parser.add_argument("--strip-order", type=int, default=6)
    parser.add_argument("--disk-storage", action="store_true")
    args = parser.parse_args()
    with open(args.path) as file:
        data = json.load(file)
    rows = data if isinstance(data, list) else data["corrected"]
    print(json.dumps(study(rows, args.bins, args.strip_order, disk_storage=args.disk_storage), allow_nan=False))
