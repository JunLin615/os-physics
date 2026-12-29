"""Trace independent temperature discrepancies to the material fit or cell law."""
import argparse
import json
from os_physics.identify import solve as identify

if __package__:
    from .cell_reference import case as calibration
    from .aluminum_motion import properties, table
else:
    from cell_reference import case as calibration
    from aluminum_motion import properties, table


def case(local=False, limit=3000.):
    gain, q, zero = identify(**calibration())["estimates"]
    model = table()
    if local:
        model["csv_text"] = "\n".join(model["csv_text"].splitlines()[:6])
    temperatures = [81.,83.,87.,91.,94.]
    n = len(temperatures)
    e, l = zip(*(properties(t) for t in temperatures))
    model["restraint"] = dict(
        mount_K=[95.]*n, final_K=temperatures, area_m2=[1e-4]*n,
        force_gain=gain, linearity=dict(range_N=limit, quadratic_per_N=q),
        tare=dict(sensor_K=[95.]*n, datum_K=95., zero_N=zero, drift_N_K=.4),
        sources=dict(probe=dict(sensor_K=[.25]*n)),
        check=dict(source=model["source"], final_E_Pa=list(e), final_length_ratio=list(l),
                   mount_length_ratio=[properties(95.)[1]]*n))
    return model


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--local", action="store_true")
    parser.add_argument("--limit", type=float, default=3000.)
    args = parser.parse_args()
    print(json.dumps(case(args.local, args.limit)))
