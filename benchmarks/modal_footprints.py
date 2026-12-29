"""Separate support integration from modal truncation on one fixed mesh."""
import argparse
import json

from os_physics import solve
if __package__:
    from .face_drive import integrated
    from .resonance_cutoff import model
else:
    from face_drive import integrated
    from resonance_cutoff import model


def setup(modes, face, subdivisions):
    case = model(subdivisions)
    case["audit_modes"] = modes
    if face:
        case.pop("springs")
        case["face_springs"] = integrated(1, [800], .9)["face_springs"]
    return case


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", action="store_true")
    parser.add_argument("--subdivisions", type=int, default=128)
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(setup(4, True, args.subdivisions), allow_nan=False))
    else:
        for modes in (1, 4):
            for face in (False, True):
                result = solve(setup(modes, face, args.subdivisions))
                audit = result["audit"]
                print(json.dumps(dict(modes=modes, face=face, first_Hz=audit["natural_Hz"][0],
                                      rms_rad=result["exposures"][0]["linear_rms_rad"],
                                      error_rad=audit["error_rms_rad"][0],
                                      band_errors_rad=[b["linear_rms_rad"][0]
                                                       for b in audit["error_bands"]])))
