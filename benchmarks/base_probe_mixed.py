"""Mixed damping and a nearly triple pole in a registered synthetic history."""
import argparse
import json

import numpy as np
from scipy.linalg import eigh

from os_physics.solid_modes import _system
from .base_probe_gate_holdout import compare
from .base_probe_mesh import case


def inputs():
    data = case([4, 2, 3], "")
    del data["acceleration_logs"]
    _, k, m, _, _ = _system(**data["structure"])
    omega = np.sqrt(eigh(k, m)[0])
    target = omega[109]
    data.update(source="Synthetic mixed damping holdout", mass_per_s=0.,
                stiffness_s=2*(1+1e-10)/target, times_s=[0., .0007, .0019, .005, .007, .018],
                base_m_s2=[[x, 0., z] for x, z in zip((-.4, 1., .1, -.8, 0., 0.),
                                                      (.6, -.2, .9, 0., 0., 0.))])
    windows = [[0., .0007], [.0006, .002], [.005, .012]]+[
        [t, float(np.nextafter(t, 1.))] for t in (.0019, .008)]
    data["relative_probes"]["side"].update(
        point_m=[.2, .041, .079], axis=[.6, 0., -.8], windows_s=windows,
        readout=dict(tau_s=1/target, initial_m=32e-9), tail_correction=True)
    return data, omega


def study(digits=60):
    data, omega = inputs()
    result = compare(lambda reduced: dict(data, count=80) if reduced else data, 80, 144, digits)
    ratios = data["stiffness_s"]*omega[80:]/2
    result.update(target_rad_s=omega[109], omitted_under=int((ratios < 1).sum()),
                  omitted_over=int((ratios > 1).sum()),
                  time_check=(np.abs(result["prediction_minus_residues_m"]) <= 1e-16).tolist())
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", choices=["reduced", "full"])
    parser.add_argument("--digits", type=int, default=60)
    args = parser.parse_args()
    try:
        if args.emit:
            result, _ = inputs()
            if args.emit == "reduced":
                result["count"] = 80
        else:
            result = study(args.digits)
    except (ValueError, ArithmeticError, np.linalg.LinAlgError) as exc:
        result = dict(unresolved=str(exc))
    print(json.dumps(result, allow_nan=False))
