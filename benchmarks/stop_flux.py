"""Synthetic equal and opposite contact heat loads on a prescribed face."""
import argparse
import json

from benchmarks.stop_patch import case


def model(clip=True, tolerance=1e-9):
    data = case()
    part = data.pop("model")
    part["source"] = "Synthetic uniform 25 MPa contact, linear temperature gradient"
    part["anchors"]["cold"]["displacement_m"][0] = 1e-5
    if clip:
        stop = part["anchors"]["shoe"]["stop"]
        del stop["subdivisions"]
        stop["clip_P1"] = True
    data.update(stop=data.pop("anchor"), bath_K=305., tolerance_Pa=3e7)
    if tolerance is not None:
        data["contact_tolerance_W"] = tolerance
    part["thermal"].update(times_s=[0., 1.], capacity_J_m3K={"metal": 1e6},
                           initial_K=300., fixed_K=dict(cold=[300., 300.], warm=[300., 310.]),
                           stop_feedback=data)
    return part


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sampled", action="store_true")
    parser.add_argument("--pressure-only", action="store_true")
    args = parser.parse_args()
    print(json.dumps(model(not args.sampled, None if args.pressure_only else 1e-9)))
