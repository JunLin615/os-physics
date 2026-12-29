"""Bound the diagonal gauge difference under a continuous, segmented clock."""
import argparse
import json

import numpy as np

from .base_band import experiment
from .base_gauge_bounds import exact


def arms(times, cuts_s):
    """Signed durations (s) from the 30 ms anchor spent in each clock segment."""
    cuts = np.asarray(cuts_s, float)
    if cuts.ndim != 1 or not np.all((cuts > 0) & (cuts < .1)) or np.any(np.diff(cuts) <= 0):
        raise ValueError("cuts must increase strictly inside the shutter")
    lo, hi = np.r_[0., cuts], np.r_[cuts, .1]
    return np.clip(np.asarray(times)[:, None], lo, hi) - np.clip(.03, lo, hi)


def audit(cuts_s=(.03,), offset_s=.001, ppm=2000., panels=64, limit=62.6e-6, delay_s=.001):
    if (not 0 <= offset_s < np.inf or not 0 <= ppm < 1e6 or type(panels) is not int
            or panels < 1 or not np.isfinite(limit)):
        raise ValueError("need finite offset and limit, monotone rates and positive panel count")
    case = experiment(128, delay_s, .012, 3)
    offsets = np.linspace(-offset_s, offset_s, panels+1)
    squares = (4000., 12000.)
    channels = []
    nominal = np.zeros((2, len(offsets)))
    gradients = np.zeros((*nominal.shape, len(cuts_s)+1))
    allowance = 0.
    for sign, name in ((-1, "xz"), (1, "yz")):
        gauge = case["gauges"][name]
        times = np.asarray(gauge["sample_times_s"])
        tau = gauge["readout"]["tau_s"]
        sensitivity = arms(times, cuts_s)*1e-6
        radius = np.abs(sensitivity).sum(axis=1)*ppm
        start, end = gauge["window_s"]
        if np.any(times-offset_s-radius < start) or np.any(times+offset_s+radius > end):
            raise ValueError("segmented clock leaves shutter")
        channels.append((sign, times, tau, sensitivity))
        t = times + offsets[:, None]
        for k, square in enumerate(squares):
            value = exact(t, tau, square)
            # Filter ODE supplies the derivative at zero drift for each offset.
            slope = (exact(t, 0., square)-value)/tau
            nominal[k] += .5*sign*value.mean(axis=1)
            gradients[k] += .5*sign*(slope @ sensitivity)/len(times)
        # Offset interpolation at fixed rates, plus rate Taylor remainder
        # at fixed grid offsets. Each projected mode has |y''| <= 1.25.
        allowance += 1.25*(max(np.diff(offsets))**2/8 + np.mean(radius**2)/2)

    def enclose(indices):
        center = nominal[indices].sum(axis=0)
        gradient = gradients[indices].sum(axis=0)
        span = ppm*np.abs(gradient).sum(axis=1)
        error = float(len(indices)*allowance)
        row = dict(bound=error, enclosure=[])
        for sense, label in ((-1, "min"), (1, "max")):
            index = np.argmax(sense*center + span)
            row["enclosure"].append(float(center[index]+sense*(span[index]+error)))
            rates = sense*ppm*np.sign(gradient[index])
            # Actual nonlinear witness, not the linearized envelope.
            value = 0.
            for sign, times, tau, sensitivity in channels:
                t = times + offsets[index] + sensitivity @ rates
                value += .5*sign*sum(exact(t, tau, squares[k]).mean() for k in indices)
            row[label] = dict(offset_s=float(offsets[index]), rates_ppm=rates.tolist(),
                              strain=float(value))
        return row

    shear, axial, full = map(enclose, ([0], [1], [0, 1]))
    low, high = full["enclosure"]
    return dict(delay_s=delay_s, cuts_s=list(cuts_s), offset_s=offset_s, ppm=ppm, panels=panels,
                upper_limit=limit, shear=shear, omitted=axial, full=full,
                separate_sum=(np.array(shear["enclosure"])+axial["enclosure"]).tolist(),
                decision="within" if high <= limit else "exceeds" if low > limit else "unresolved")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cuts-s", type=float, nargs="*", default=[.03])
    parser.add_argument("--offset-s", type=float, default=.001)
    parser.add_argument("--delay-s", type=float, default=.001)
    parser.add_argument("--ppm", type=float, default=2000.)
    parser.add_argument("--panels", type=int, default=64)
    parser.add_argument("--limit", type=float, default=62.6e-6)
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    if args.emit:
        case = experiment(128, args.delay_s, .012, 3)
        case["pairs"]["diagonal"]["shared_segments"] = dict(
            anchor_s=.03, cuts_s=args.cuts_s, panels=args.panels,
            rates_ppm=[[-args.ppm, args.ppm]]*(1+len(args.cuts_s)),
            offset_s=[-args.offset_s, args.offset_s])
        print(json.dumps(case, allow_nan=False))
    else:
        del args.emit
        print(json.dumps(audit(**vars(args)), allow_nan=False))
