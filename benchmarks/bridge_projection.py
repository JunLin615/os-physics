"""Generate two synthetic gauges on a pair of moving side plates."""
from copy import deepcopy
import json
from pathlib import Path


def case():
    data = json.loads((Path(__file__).resolve().parents[1]/"studies/patch_array.json").read_text())
    side = data["sensors"].pop("side")
    for name, y, sign in [("low",0.,-1), ("high",.5,1)]:
        row = deepcopy(side)
        for mesh in ("surface", "patch"):
            for xyz in row[mesh]["nodes_m"]:
                xyz[1] = y+.25*xyz[1]
                xyz[2] *= .25
        # Independent coupon records on distinct patches. Each carries
        # the same rigid motion and an opposite transverse displacement.
        for snapshot in row["displacement_m"]:
            snapshot[2][0] = snapshot[0][0]+.25*(snapshot[2][0]-snapshot[0][0])
            for vector in snapshot:
                vector[1] += sign*1e-9
        data["sensors"][name] = row
    data["projections"] = dict(opening=dict(
        window_s=[.5,1], weights=dict(low=[0,-1,0], high=[0,1,0]),
        registration=dict(cone_rad=.01, datum_m=.001, sensor_m=.0002)))
    return data


if __name__ == "__main__":
    print(json.dumps(case(), allow_nan=False))
