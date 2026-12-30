"""Cross shoe readout refinement with tetrahedral orientation at fixed stations."""
import argparse
import json
from math import lcm

from .fixture_paired import contrasts
from .fixture_source import stations
from .fixture_trace_holdout import compare


def study(trace_plane=4, mechanical_plane=1, mechanical_layers=4, gradient=False,
          max_steps=16):
    if any(type(n) is not int or n < 1 for n in (trace_plane, mechanical_plane,
                                                  mechanical_layers, max_steps)):
        raise ValueError("positive integer counts required")
    points, weights = stations()
    rows = []
    cut_plane = lcm(4, mechanical_plane, 2*trace_plane)
    for reverse_z in (False, True):
        rows.extend(compare(cut_plane=cut_plane, trace_planes=(trace_plane, 2*trace_plane),
                            reverse_z=reverse_z, gradient=gradient, max_steps=max_steps,
                            mechanical_plane=mechanical_plane, mechanical_layers=mechanical_layers,
                            probes=points))
    # First axis is thermal trace refinement. Second is the reflected diagonal.
    effects = contrasts([r["run"] for r in rows], weights)
    names = dict(thermal="trace", mechanical="reflection",
                 thermal_at_fine_mechanical="trace_at_reflected",
                 mechanical_at_fine_thermal="reflection_at_fine_trace",
                 interaction="interaction")
    return dict(points_m=points.tolist(), normalized_weights=weights.tolist(), rows=rows,
                effects={names[k]: v for k, v in effects.items()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("trace-plane", "mechanical-plane", "mechanical-layers", "max-steps"):
        parser.add_argument("--"+name, type=int, default=argparse.SUPPRESS)
    parser.add_argument("--gradient", action="store_true")
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
