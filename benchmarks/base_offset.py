"""Separate timing, mesh and time discretization on a fixed-damping support."""
import argparse
import json

import numpy as np

from .base_critical import audit


def compare(divisions=(1, 2, 3), steps=8, mass_per_s=216.83874299135,
            offsets_s=(-.001, 0., .001)):
    """Compare each coarser calculation with nominal sampling on the finest mesh."""
    if (len(divisions) < 2 or any(type(n) is not int or n < 1 for n in divisions)
            or any(a >= b for a, b in zip(divisions, divisions[1:]))):
        raise ValueError("provide increasing positive mesh divisions")
    if mass_per_s is None:
        raise ValueError("fix the mass damping coefficient for every mesh")
    offsets = list(offsets_s)
    if offsets.count(0.) != 1 or len(set(offsets)) != len(offsets):
        raise ValueError("use distinct offsets including zero")
    zero = offsets.index(0.)
    runs = [audit(n, steps, mass_per_s=mass_per_s, offsets_s=offsets)
            for n in divisions]

    def matrix(run, key):
        return np.asarray(run[key]).reshape(len(offsets), -1)

    fine = matrix(runs[-1], "reference_rad")
    comparisons = []
    for run in runs:
        response = matrix(run, "reference_rad")
        clock = response-response[zero]
        numerical = matrix(run, "total_rad")
        comparisons.append(dict(
            divisions=run["divisions"], frequency_Hz=run["frequency_Hz"],
            ratio=run["ratio"], tetrahedra=run["tetrahedra"],
            modal_max_knot_error_rad=run["modal_max_knot_error_rad"],
            mesh_rad=(response[zero]-fine[zero]).tolist(),
            clock_rad=clock.tolist(),
            interaction_rad=(clock-(fine-fine[zero])).tolist(),
            interpolation_rad=matrix(run, "interpolation_rad").tolist(),
            integration_rad=matrix(run, "integration_rad").tolist(),
            total_rad=(response+numerical-fine[zero]).tolist()))
    return dict(mass_per_s=mass_per_s, steps_per_ramp=steps, offsets_s=offsets,
                nominal_s=runs[-1]["nominal_s"], fine_reference_rad=fine[zero].tolist(),
                comparisons=comparisons)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", type=int, nargs="+", default=[1, 2, 3])
    parser.add_argument("--steps", type=int, default=8)
    parser.add_argument("--mass-per-s", type=float, default=216.83874299135)
    parser.add_argument("--offsets-s", type=float, nargs="+", default=[-.001, 0., .001])
    print(json.dumps(compare(**vars(parser.parse_args())), allow_nan=False))
