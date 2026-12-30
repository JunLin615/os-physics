"""Compare geometric edge transport with end-state coverage changes."""
import json

from os_physics.contact_edge import storage
from .shoe_partner_history import crossing


def study(rows, order):
    result = []
    for a, b in zip(rows, rows[1:]):
        x, y = a["partner"], b["partner"]
        r = storage(a["yz_m"], a["local_faces"], [x["shoe_xyz_m"], y["shoe_xyz_m"]],
                    a["local_faces"], [x["platen_xyz_m"], y["platen_xyz_m"]],
                    x["kn_Pa_m"], x["kt_Pa_m"], a["mu"], order)
        r["closure_m2"] = (r["exit"]["area_m2"]-r["entry"]["area_m2"]
                           +x["clipped"]["uncovered_m2"]-y["clipped"]["uncovered_m2"])
        result.append(r)
    return result


if __name__ == "__main__":
    rows = crossing()
    for n in (2, 4, 8):
        print(json.dumps(dict(order=n, legs=study(rows, n)), allow_nan=False))
