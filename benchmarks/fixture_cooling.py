"""Compare extra cooling with P1 or mechanical Q1 temperature under feedback."""
import argparse
import json

from .fixture_seeds import pair
from .fixture_source import stations


def study(thermal_plane=4, thermal_layers=8, mechanical_plane=2, mechanical_layers=4,
          reverse_z=False, mechanical_cooling=False, max_steps=16, adjoint=False,
          project_shoe=False, trace_plane=None):
    points, weights = stations()
    row = pair(mechanical_plane, mechanical_layers, reverse_z,
               thermal_plane=thermal_plane, thermal_layers=thermal_layers,
               heater_W=1.e-5, probes=points, mechanical_cooling=mechanical_cooling,
               adjoint=adjoint, project_shoe=project_shoe, trace_plane=trace_plane,
               max_steps=max_steps)
    row.update(requested_W=1.e-5, points_m=points.tolist(),
               normalized_weights=weights.tolist())
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("thermal-plane", "thermal-layers", "mechanical-plane",
                 "mechanical-layers", "max-steps"):
        parser.add_argument("--"+name, type=int, default=argparse.SUPPRESS)
    parser.add_argument("--trace-plane", type=int)
    parser.add_argument("--project-shoe", action="store_true")
    parser.add_argument("--adjoint", action="store_true")
    parser.add_argument("--mechanical-cooling", action="store_true")
    parser.add_argument("--reverse-z", action="store_true")
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
