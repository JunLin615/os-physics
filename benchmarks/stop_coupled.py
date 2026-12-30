"""Corner load on a thermally reversing bar with a sampled oblique stop."""
import argparse
import json

from benchmarks.stop_hidden import setup
from os_physics import solve


def case(layers=1, load_N=.5, panels=2, tolerance_s=1.e-5):
    model, _ = setup(1)
    model["parts"]["bar"]["shape"][2] = layers
    data = solve(model)["case"]
    s = data["structure"]
    corner = s["nodes_m"].index([.02, .01, .01])
    s["loads_N"][corner][0] = load_N
    data["stop_crossings"]["readout"].update(
        free_peak=True, window_panels=1, window_cut_s=1.e-8,
        coupled_panels=panels, tolerance_s=tolerance_s)
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--layers", type=int, default=1)
    parser.add_argument("--load", type=float, default=.5)
    parser.add_argument("--panels", type=int, default=2)
    parser.add_argument("--tol", type=float, default=1.e-5)
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    data = case(args.layers, args.load, args.panels, args.tol)
    print(json.dumps(data if args.emit else solve(data)["stop_crossings"]["readout"], allow_nan=False))
