"""Compare P2 and Q2 through the same realization of a correlated random drive."""
import argparse
import json

import numpy as np
from os_physics import solve

if __package__:
    from .graded_modes import case
    from .footprint_reference import hex_transfer, reduce
else:
    from graded_modes import case
    from footprint_reference import hex_transfer, reduce


def comparison(subdivisions):
    model = case()
    spectrum = model["cross_spectrum"]
    spectrum.pop("element_fields")
    spectrum.update(frequencies_Hz=[1074, 1090, 1106], subdivisions=subdivisions)
    result = solve(model)
    hz = np.asarray(result["frequencies_Hz"])
    points = np.array(model["structure"]["nodes_m"])[model["observe"]]
    _, q = hex_transfer(2, points, hz)
    p = np.array(result["transfer_real"])+1j*np.array(result["transfer_imag"])
    _, a = reduce(model, hz, p)
    _, b = reduce(model, hz, q)
    diff, _ = reduce(model, hz, p-q)

    def table(z):
        near, far = z.T
        return np.column_stack((hz, near.real, near.imag, far.real, far.imag)).tolist()

    # Transfer tables already include the delay on the edge pattern.
    spectrum["inputs"] = [dict(name=row["name"], transfer=table(a[:, :, i]),
                               reference_transfer=table(b[:, :, i]))
                          for i, row in enumerate(spectrum["inputs"])]
    spectrum["bands_Hz"] = [[1086, 1094]]
    study = dict(kind="shutter", frame="bench", source="Synthetic P2 vs Q2, edge delay included",
                 windows_s=[result["exposures"][0]["window_s"]], baseline_m=result["baseline_m"],
                 cross_spectrum=spectrum)
    return study, diff["rms_rad"], np.max(abs(np.angle(a*b.conj())), axis=0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", action="store_true")
    parser.add_argument("--subdivisions", type=int, default=8)
    args = parser.parse_args()
    study, direct, phases = comparison(args.subdivisions)
    if args.emit:
        print(json.dumps(study, allow_nan=False))
    else:
        data = solve(study)
        np.testing.assert_allclose(data["difference"]["exposures"][0]["linear_rms_rad"], direct)
        for p, q, d in zip(data["quadrature"], data["reference"]["quadrature"],
                            data["difference"]["quadrature"]):
            print(json.dumps(dict(samples=p["samples"], p2_rad=p["linear_rms_rad"][0],
                                  q2_rad=q["linear_rms_rad"][0], error_rad=d["linear_rms_rad"][0])))
        print(json.dumps(dict(max_phase_difference_rad=phases.tolist())))
