"""Fit load-cell gain, curvature and zero, then check independent loads and coupons."""
import argparse
import json

from os_physics import solve

if __package__:
    from .aluminum_motion import table, properties
else:
    from aluminum_motion import table, properties


def case(repeat=False):
    gain, q, zero = 1.01, -2e-6, -1.5
    def indication(force):
        return gain*force + q*force**2 + zero
    runs = []
    for i, standard in enumerate([0.,1500.,1500. if repeat else -1500.,2200.,-2200.]):
        temperature = [95.,95.,95.,81.,117.][i]
        model = dict(table(), restraint=dict(
            area_m2=[.0001], mount_K=[95.], final_K=[temperature],
            force_gain=gain, linearity=dict(range_N=3000., quadratic_per_N=q),
            standard_N=[standard],
            tare=dict(sensor_K=[95.], datum_K=95., zero_N=zero, drift_N_K=.4),
            sources=dict(scale=dict(standard_N=[.0002*standard]),
                         probe=dict(sensor_K=[.25]))))
        result = solve(model)["restraint"]
        def reading(path, value, factors):
            return dict(path="restraint/"+path+"/0", value=value, sigma=.5,
                        shared={name:v[0] for name,v in result[factors].items()})
        rows = [reading("standard_indicated_N", indication(standard), "standard_shared_N")]
        if i >= 3:
            e, length = properties(temperature)
            rows.append(reading("indicated_N", indication(-1e-4*e*(length/properties(95.)[1]-1)),
                                "indicated_shared_N"))
        runs.append(dict(name=f"check{i}", model=model, observations=rows, holdout=i>=3,
                         bindings={"restraint/force_gain":"gain",
                                   "restraint/linearity/quadratic_per_N":"curve",
                                   "restraint/tare/zero_N":"zero"}))
    # Start repeated positive loads on a member of the indistinguishable family.
    initial = dict(gain=gain+1500*q if repeat else 1., curve=0., zero=zero if repeat else 0.)
    return dict(source="Synthetic reference forces and restrained aluminum loads",
                initial=initial, experiments=runs, diagnose_null=True, slope_scales=dict(curve=1e-6))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repeat", action="store_true")
    print(json.dumps(case(parser.parse_args().repeat)))
