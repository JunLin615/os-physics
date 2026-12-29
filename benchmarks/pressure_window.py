"""Joint readout uncertainty with synthetic pressure sensitivity."""
import argparse
import json
from os_physics.project import run
if __package__:
    from .paired_window import study
else:
    from paired_window import study


def request(coefficient):
    data = study(0.)
    for model in (data["model"], data["comparison"]["model"]):
        model["xy_m"] = [[x*.001,y*.001] for x in (1.1,4.1,8.1) for y in (2.3,5.3,9.3)]
        model["pressure_optic"] = dict(source="synthetic hydrostatic sensitivity",
                                      dn_per_Pa=coefficient, range_Pa=[-2e7,2e7])
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", type=float)
    arg = parser.parse_args().emit
    if arg is not None:
        print(json.dumps(request(arg)))
    else:
        for c in (-1e-11,0,1e-11):
            result = run(request(c),"ensemble")["comparison"]["effects"][0]
            print(c, {key:result[key] for key in ("mean_improvement","exceed_a","exceed_b","better")})
