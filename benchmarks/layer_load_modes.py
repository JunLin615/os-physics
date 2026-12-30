"""Two physical force-error patterns on the cold axial rod."""
import argparse
import json
from os_physics import solve
from .layer_meter import meter


def model(percent, center):
    data = meter(center=center)
    modes = {"traction": {}, "inertia": {}}
    for name, section in data["stress_sections"].items():
        x, y, z = section["lower_m"]
        _, Y, Z = section["upper_m"]
        force = (Y-y)*(Z-z)*7e6*percent/100
        modes["traction"][name] = force
        modes["inertia"][name] = -force*(1-x/.02)
    data["section_meter"]["shared_modes_N"] = modes
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", action="store_true")
    if parser.parse_args().emit:
        print(json.dumps(model(1, 91.5), allow_nan=False))
    else:
        for center in (83.5, 91.5):
            for percent in (1, 5):
                result = solve(model(percent, center))["mechanics"]["section_meter"]
                print(json.dumps(dict(center=center, percent=percent, report=result), allow_nan=False))
