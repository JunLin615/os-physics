"""Keep offset and rate identical across omitted and retained gauge modes."""
import argparse
import json

import numpy as np

from .base_drift import request
from .base_gauge_bounds import exact


def audit(offset_s=.001, ppm=2000., panels=64, limit=62.6e-6):
    if (not 0 <= offset_s < np.inf or not 0 <= ppm < 1e6 or type(panels) is not int
            or panels < 1 or not np.isfinite(limit)):
        raise ValueError("need finite offset and limit, monotone rate and positive panel count")
    case = request(3, ppm, panels)
    offsets = np.linspace(-offset_s, offset_s, panels+1)
    rates = np.linspace(-ppm, ppm, panels+1)
    modes = np.zeros((2, len(offsets), len(rates)))
    bound = 0.
    for sign, name in [(-1, "xz"), (1, "yz")]:
        gauge = case["gauges"][name]
        t = np.asarray(gauge["sample_times_s"])
        arm = (t-.03)*1e-6
        at = t + offsets[:, None, None] + rates[:, None]*arm
        start, end = gauge["window_s"]
        if at.min() < start or at.max() > end:
            raise ValueError("clock rectangle exceeds shutter")
        for field, square in zip(modes, (4000., 12000.)):
            field += sign*.5*exact(at, gauge["readout"]["tau_s"], square).mean(axis=-1)
        # Bilinear interpolation is two linear interpolations. Each has
        # unit sup norm, so the directional error allowances add.
        bound += 1.25*(max(np.diff(offsets))**2 + np.mean(arm**2)*max(np.diff(rates))**2)/8

    def describe(values, error):
        row = dict(bound=float(error), enclosure=[float(values.min()-error), float(values.max()+error)])
        for key, index in (("min", values.argmin()), ("max", values.argmax())):
            i, j = np.unravel_index(index, values.shape)
            row[key] = dict(offset_s=float(offsets[i]), rate_ppm=float(rates[j]),
                            strain=float(values[i, j]))
        return row

    shear, axial = [describe(mode, bound) for mode in modes]
    full = describe(modes.sum(axis=0), 2*bound)
    low, high = full["enclosure"]
    return dict(offset_s=offset_s, ppm=ppm, panels=panels, upper_limit=limit,
                shear=shear, omitted=axial, full=full,
                separate_sum=(np.array(shear["enclosure"])+axial["enclosure"]).tolist(),
                decision="within" if high <= limit else "exceeds" if low > limit else "unresolved")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offset-s", type=float, default=.001)
    parser.add_argument("--ppm", type=float, default=2000.)
    parser.add_argument("--panels", type=int, default=64)
    parser.add_argument("--limit", type=float, default=62.6e-6)
    print(json.dumps(audit(**vars(parser.parse_args())), allow_nan=False))
