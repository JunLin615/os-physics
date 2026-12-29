"""Compare one- and two-temperature tare checks under synthetic load-cell drift."""
import argparse
import json

from os_physics import solve

if __package__:
    from .coupon_fit import case as base
else:
    from coupon_fit import case as base


def case(split=True):
    req = base()
    req.update(initial=dict(mount=96., zero=0., drift=0.), slope_scales=dict(drift=1.))
    for i, (run, sensor) in enumerate(zip(req["experiments"], [90.,95.,100.,115.])):
        run["bindings"] = {"restraint/mount_K/0":"mount", "restraint/tare/zero_N":"zero",
                           "restraint/tare/drift_N_K":"drift"}
        model = run["model"]["restraint"]
        model.update(area_m2=[1e-4], force_gain=1.,
                     tare=dict(sensor_K=[sensor], datum_K=95., zero_N=0., drift_N_K=0.))
        tare = -3.+.4*(sensor-95.)
        obs = run["observations"][0]
        factors = solve(run["model"])["restraint"]["indicated_shared_N"]
        obs.update(path="restraint/indicated_N/0", value=obs["value"]+tare,
                   shared={k:v[0] for k,v in factors.items()})
        # Two independent checks at the same temperature, or one at each extreme.
        for _ in range(([1,0,1,0] if split else [0,2,0,0])[i]):
            run["observations"].append(dict(path="restraint/unloaded_N/0", value=tare, sigma=.5))
    return req


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repeat", action="store_true")
    print(json.dumps(case(not parser.parse_args().repeat)))
