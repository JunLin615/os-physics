"""Separate base, transfer, interaction and spatial effects for a multitone exposure."""
import argparse
import json

import numpy as np

from os_physics import solve
if __package__:
    from .drive_holdout import case, probes, LAG, OFFSET
else:
    from drive_holdout import case, probes, LAG, OFFSET


LINES = [500, 1200, 4000]
WINDOWS = [[0, .00025, OFFSET, OFFSET+.00025], [0, .0000625, OFFSET, OFFSET+.0000625]]


def base(grid):
    r = np.asarray(grid)/1150
    z = .25e-6/(1-r*r+.16j*r)
    return np.column_stack((grid, z.real, z.imag)).tolist()


def transfer(grid, n):
    setup = case(n, grid, 9e7)
    for field in ("delays", "exposure", "audit_modes"):
        del setup[field]
    samples = solve(setup)["samples"]
    z = np.array([probes(sample) for sample in samples])/1e-6
    return np.column_stack((grid, z[:, 0].real, z[:, 0].imag,
                            z[:, 1].real, z[:, 1].imag)).tolist()


def model(n):
    data = dict(base_m=base([350, 650, 1100, 1300, 3850, 4150]),
                transfer=transfer([490, 510, 1190, 1210, 3990, 4010], n), delay_s=LAG)
    return dict(kind="shutter", frame="bench", source=f"synthetic root spectrum n={n}",
                baseline_m=.09, windows_s=WINDOWS, spectrum=dict(lines_Hz=LINES,
                inputs=dict(root=data)))


def study(n):
    if __package__:
        from .shutter_reference import responses
    else:
        from shutter_reference import responses
    setup = model(n)
    data = setup["spectrum"]["inputs"]["root"]

    def predict(**overrides):
        updated = dict(setup["spectrum"], inputs=dict(root=dict(data, **overrides)))
        rows = solve(dict(setup, spectrum=updated))["exposures"]
        return np.array([row["reading_rad"] for row in rows])

    h, b = transfer(LINES, n), base(LINES)
    both = predict()
    direct = predict(transfer=h, base_m=b)
    base_delta = predict(transfer=h)-direct
    transfer_delta = predict(base_m=b)-direct
    # Independent endpoint integration of Q2 displacement scaled from 1 µm excitation.
    delta = np.zeros(len(WINDOWS))
    start, stop = np.asarray(WINDOWS).reshape(-1, 2, 2).transpose(2, 0, 1)
    for (hz, re, im), (_, q2) in zip(b, responses(n, LINES, 9e7, modes=4), strict=True):
        iw = 2j*np.pi*hz
        gain = (np.exp(iw*(stop-LAG))-np.exp(iw*(start-LAG)))/(iw*(stop-start))
        near, far = (q2*(re+1j*im)*1e6*gain).real.T
        delta += near-far
    ref = np.arctan2(delta, .09)
    return dict(n=n, lines_Hz=LINES, windows_s=WINDOWS, predicted_rad=both.tolist(),
                reference_rad=ref.tolist(), base_rad=base_delta.tolist(),
                transfer_rad=transfer_delta.tolist(),
                interaction_rad=(both-direct-base_delta-transfer_delta).tolist(),
                spatial_rad=(direct-ref).tolist(), total_rad=(both-ref).tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", action="store_true")
    parser.add_argument("--n", type=int, default=2)
    args = parser.parse_args()
    if args.n < 1:
        parser.error("n must be positive")
    print(json.dumps((model if args.emit else study)(args.n), allow_nan=False))
