"""Separate apparent gauge drift from expansion using a restrained coupon."""
import argparse
import json
from pathlib import Path

from os_physics import solve
from os_physics.identify import solve as fit


def experiment(change, locked, held=False):
    pane = json.loads((Path(__file__).parents[1]/"examples/gauge.json").read_text())
    pane["parts"]["bar"]["shape"] = [1,1,1]
    del pane["anchors"]["grid"]["window_m"]
    if not locked:
        del pane["anchors"]["right"]["fixed_axes"]
    pane["thermal"]["fixed_K"] = dict(left=300+change, right=300+change)
    calibration = dict(source="synthetic linear drift", zero_strain=0.,
                       drift_per_K=0., range_delta_K=[-10.,15.])
    pane["strain_gauges"] = dict(grid=dict(anchor="grid", axis=[1,0,0], calibration=calibration))
    model = solve(pane)["case"]
    prefix = "structure/strain_gauges/grid/"
    bindings = {"structure/materials/0/alpha_per_K": "alpha",
                prefix+"calibration/zero_strain": "zero",
                prefix+"calibration/drift_per_K": "drift"}
    value = 1e-6*(3 + change*(-2 if locked else 18))
    return dict(name=("locked " if locked else "free ")+str(change), model=model,
                holdout=held, bindings=bindings, observations=[
                    dict(path=prefix+"indicated_strain", sigma=1e-6, value=value)])


def case(locked=True):
    runs = [experiment(d, False) for d in (0, 5, 10)]
    if locked:
        runs.append(experiment(10, True))
    runs.extend(experiment(-10, fixed, True) for fixed in (False,True))
    return dict(source="synthetic coupon at uniform temperatures, independent 1 microstrain",
                initial=dict(alpha=18e-6, zero=3e-6, drift=0.),
                slope_scales=dict(alpha=1e-5, drift=1e-6), diagnose_null=True, experiments=runs)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", choices=["free","both"])
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(case(args.emit == "both")))
    else:
        for locked in (False, True):
            r = fit(**case(locked))
            print(json.dumps(dict(locked=locked, rank=r["rank"], estimates=r["estimates"], std=r["std"],
                                  unresolved=[row["unresolved_mixed_sensitivity"] for row in r["holdout"]])))
