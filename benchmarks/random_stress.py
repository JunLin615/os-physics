"""Compare displacement, stress and dissipation for a moving graded bed."""
import argparse
import json

import numpy as np
from os_physics import solve

if __package__:
    from .drive_graded import graded
else:
    from drive_graded import graded


def model(n, grade):
    hz = [400, 500, 600]
    case = graded(n, hz, grade)
    for key in ("audit_modes", "drive_Hz", "prescribed_real_m", "prescribed_imag_m", "delays"):
        del case[key]
    fixed = np.array(case["structure"]["fixed"])
    y = np.asarray(case["structure"]["nodes_m"])[fixed//3, 1]
    shift = (fixed % 3 == 2).astype(float)
    tilt = shift*(2*y/.03-1)
    case["cross_spectrum"] = dict(
        frequencies_Hz=hz, subdivisions=4, element_fields=True,
        inputs=[dict(name="translation", pattern=shift.tolist()),
                dict(name="edge", pattern=tilt.tolist(), delay_s=.0001)],
        real_m2_Hz=[[[1e-16, 0], [0, 1e-16]]]*3,
        imag_m2_Hz=[[[0, .8e-16], [-.8e-16, 0]]]*3)
    return case


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--n", type=int, default=1)
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(model(args.n, .9)))
    else:
        for grade in (-.9, 0., .9):
            result = solve(model(args.n, grade))
            fields = result["element_fields"]
            print(json.dumps(dict(n=args.n, grade=grade, max_cell_Pa=max(fields["von_mises_rms_Pa"]),
                                  solid_energy_J=sum(fields["mean_strain_energy_J"]),
                                  exposure_rad=result["exposures"][0]["linear_rms_rad"],
                                  damping_W=result["damping_W"],
                                  cell_minus_global_W=sum(fields["damping_W"])-result["damping_W"])))
