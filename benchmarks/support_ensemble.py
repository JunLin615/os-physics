"""Correlated mount stiffness, input delay and detector timing scenarios."""
import argparse
import json

from os_physics.ensemble import solve
if __package__:
    from .footprint_reference import fixed_case
else:
    from footprint_reference import fixed_case


def study(n=1):
    model = fixed_case(n, True)
    model["exposure"]["windows_s"].append([0, 62.5e-6, -90e-6, -27.5e-6])
    spring = "springs/0/stiffness_N_m"
    delay = "cross_spectrum/inputs/1/delay_s"
    clock = "exposure/far_offset_s"
    samples = []
    for sign in (-1, 1):
        for timing in (-1, 1):
            samples.append(dict(probability=.25, values={
                spring: 9e7+sign*9e6, delay: 1e-4-sign*2e-5, clock: 9e-5+timing*1e-5}))
    readings = {f"exposures/{i}/linear_rms_rad": "rad" for i in range(2)}
    return dict(source="Synthetic two-state support with independent clock, equal probabilities",
                model=model, parameters={spring: "N/m", delay: "s", clock: "s"},
                readings=readings, samples=samples)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--n", type=int, default=1)
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    case = study(args.n)
    print(json.dumps(case if args.emit else solve(**case), allow_nan=False))
