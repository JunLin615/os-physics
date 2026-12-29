"""Resolve within-cell variation of elastic von Mises stress on the graded root."""
import argparse
import json

import numpy as np
from os_physics import solve
if __package__:
    from .graded_modes import case
else:
    from graded_modes import case


def study(grade):
    setup = case(grade)
    setup["cross_spectrum"]["element_fields"] = True
    return setup


def report(model):
    data = solve(model)
    fields = data["element_fields"]
    vertices = np.asarray(fields["vertex_von_mises_rms_Pa"])
    i, j = np.unravel_index(vertices.argmax(), vertices.shape)
    mesh = model["structure"]
    corner = mesh["tetrahedra"][i][j]
    return dict(cell=int(i), vertex=corner, location_m=mesh["nodes_m"][corner],
                maximum_Pa=float(vertices[i, j]),
                same_cell_centroid_Pa=fields["centroid_von_mises_rms_Pa"][i],
                same_cell_volume_rms_Pa=fields["von_mises_rms_Pa"][i],
                loss_error_W=sum(fields["damping_W"])-data["damping_W"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(study(.9), allow_nan=False))
    else:
        for grade in (-.9, 0., .9):
            print(json.dumps(dict(grade=grade, **report(study(grade))), allow_nan=False))
