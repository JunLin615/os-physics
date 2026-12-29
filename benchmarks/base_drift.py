"""Check common trigger drift and the missing axial mode of the synthetic tetrahedron."""
import argparse
import json

import numpy as np

from os_physics.solid_gauges import base_gauges
from .base_band import experiment
from .base_gauge_bounds import exact


def request(count, ppm, panels):
    case = experiment(128, .001, .012, count)
    case["pairs"]["diagonal"]["shared_rate"] = dict(
        anchor_s=.03, rate_ppm=[-ppm, ppm], panels=panels)
    return case


def audit(ppm=2000., panels=64):
    ranges = {}
    for count in (2, 3):
        case = request(count, ppm, panels)
        pair = base_gauges(**case)["pairs"]["diagonal"]
        ranges[str(count)] = pair["sampled"]["shared_rate_range"]

    # Independent closed-form axial-mode contribution to full minus reduced.
    # The causal one-pole filters have gain <=1 on the second derivative
    # since the forcing strain and its derivative both start from zero.
    rates = np.linspace(-ppm, ppm, panels+1)
    omitted = np.zeros_like(rates)
    curvature = 0.
    for sign, name in ((-1, "xz"), (1, "yz")):
        gauge = case["gauges"][name]
        grid = np.asarray(gauge["sample_times_s"])
        arm = (grid-.03)*1e-6
        times = grid+rates[:, None]*arm
        omitted += sign*.5*exact(times, gauge["readout"]["tau_s"]).mean(axis=1)
        curvature += 1.25*np.mean(arm**2)
    error = curvature*max(np.diff(rates))**2/8
    # Transfer the reduced estimate to the full continuous-time reference.
    # Both reduced channels see the same single shear-mode strain.
    temporal = 2*1.25*max(np.diff(case["times_s"]))**2/8
    axial = np.array([omitted.min()-error, omitted.max()+error])
    full = ranges["2"]["enclosure"]+axial+np.array([-temporal, temporal])
    return dict(ranges=ranges, axial_enclosure=axial.tolist(), reduced_time_bound=float(temporal),
                full_from_reduced=full.tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ppm", type=float, default=2000.)
    parser.add_argument("--panels", type=int, default=64)
    parser.add_argument("--emit", type=int, choices=(2, 3))
    parser.add_argument("--offset-s", type=float)
    args = parser.parse_args()
    data = request(args.emit, args.ppm, args.panels) if args.emit else audit(args.ppm, args.panels)
    if args.offset_s is not None:
        if not args.emit:
            parser.error("--offset-s requires --emit")
        data["pairs"]["diagonal"]["shared_rate"]["offset_s"] = [-args.offset_s, args.offset_s]
    print(json.dumps(data, allow_nan=False))
