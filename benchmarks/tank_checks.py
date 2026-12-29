"""Independent electrical standards versus new indications in the third bath."""
import argparse
import json

from os_physics.tank_checks import solve
from .tank_references import case


def experiment():
    data, truth = case()
    # Independent test at 35 s. New bath readings at the center of interval 5.
    net = 8*(.9+.07*2.5/8-.06*5/6)
    wall = net*(.12+.04*2.5/8+.06*5/6)
    checks = [
        ["total", None, 4., 35., 4*1.04+.16+.002*35-.003*10, .02],
        ["wall", None, .5, 35., .5*.94-.06-.001*35+.004*10, .01],
        ["total", 5, None, 45.5, net*1.04+.16+.002*45.5-.003*20.5, .04],
        ["wall", 5, None, 45.5, wall*.94-.06-.001*45.5+.004*20.5, .02],
    ]
    return dict(study=data, checks=checks, standards_W=[
        [0, 8, 0, 1], [0, 8.16, 0, 1.02], [0, 8, 0, 1.02], [0, 8, 0, 0]
    ]), truth


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", action="store_true")
    inputs, truth = experiment()
    if parser.parse_args().emit:
        print(json.dumps(inputs, allow_nan=False))
    else:
        for row in solve(**inputs)["scenarios"]:
            fit = row["fit"]
            output = dict(standards_W=row["standards_W"], status=fit["status"], rank=fit["rank"])
            if "prediction" in row:
                output.update(error_J=fit["holdout"]["heat"]["total_exported_J"]-truth[-1, 3],
                              error_W=row["prediction"]["error_W"],
                              score=row["prediction"]["joint_score"])
            else:
                output.update(termination=fit["termination"], active_bounds=fit["active_bounds"])
            print(json.dumps(output, allow_nan=False))
