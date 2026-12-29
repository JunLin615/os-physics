"""Assess sensor layouts against stiffness and damping mismatch at fixed mass."""
import argparse
import json

from os_physics.modal_design import solve
if __package__:
    from .ringdown_layout import timed
else:
    from ringdown_layout import timed


def case():
    data = timed(.016, .001)
    data["parameter_cases"] = dict(
        stiffer=dict(frequency_scale=1.01, damping_ratio=.01),
        damped=dict(frequency_scale=1., damping_ratio=.015))
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", action="store_true")
    if parser.parse_args().emit:
        print(json.dumps(case()))
    else:
        for label, row in solve(**case())["layouts"].items():
            print(json.dumps(dict(layout=label, bias=row["parameter_bias"])))
