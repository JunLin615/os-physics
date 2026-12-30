"""Compare weighted and subdivided replay at equal points per clipped piece."""
import json

from os_physics.contact_replay import remesh
from .shoe_strip_balance import stroke


def compare(orders=(2, 4, 8)):
    options = dict(entry=True, ramp=True, level=0, exchange_order=4, tolerance_K=1e-16)
    prior = stroke([.16e-6, .12e-6], 1, rock_rad=[-2e-5, 2e-5], durations_s=[.001]*2, **options)
    control = stroke([.16e-6, .12e-6, .28e-6], 2, rock_rad=[-2e-5, 2e-5, -2e-5],
                     durations_s=[.001]*3, **options)
    old, final = prior[0], control[-1]

    def replay(**kwargs):
        a, b = old["local_faces"], final["local_faces"]
        row = remesh(old["yz_m"], a, ["shoe"]*len(a),
                     [(r["signed_Pa"], r["trial_Pa"]) for r in prior],
                     final["yz_m"], b, ["shoe"]*len(b),
                     final["signed_Pa"], final["trial_Pa"], .2, 1e12,
                     canonical=True, **kwargs)
        if "unresolved" in row:
            raise RuntimeError(row["unresolved"])
        return dict(opening_J=row["opening_loss_J"], closed_J=row["loss_J"],
                    total_J=row["opening_loss_J"]+row["loss_J"], force_N=row["force_N"])

    cases = []
    for n in orders:
        if type(n) is not int or n < 2 or n & (n-1):
            raise ValueError("orders must be powers of two starting at two")
        cases.append(dict(points=3*n*n, order=n, duffy=replay(duffy_order=n),
                          subdivision=replay(level=n.bit_length()-1)))
    return dict(pair_exceeded=any(r["pair_exceeded"] for r in prior+control), cases=cases)


if __name__ == "__main__":
    print(json.dumps(compare(), allow_nan=False))
