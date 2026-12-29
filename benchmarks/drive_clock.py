"""Synthetic Q2 exposure data for separating global drive lag and far clock offset."""
import argparse
import json

import numpy as np

if __package__:
    from .shutter import drive
else:
    from shutter import drive


LAG = 60e-6
OFFSET = 90e-6


def model(frequencies, n=1):
    case = drive(n)
    fixed = case["structure"]["fixed"]
    case.update(drive_Hz=frequencies,
                delays=[dict(dofs=fixed, delay_s=LAG)],
                exposure=dict(windows_s=[[0., .00025, 0., .00025],
                                         [.00025, .0005, .00025, .0005]],
                              far_offset_s=OFFSET))
    for key in ("prescribed_real_m", "prescribed_imag_m"):
        case[key] *= len(frequencies)
    return case


def study(n=2, far_only=False):
    if __package__:
        from .shutter_reference import reference
    else:
        from shutter_reference import reference
    runs = []
    for held, frequencies in [(False, [250., 500.]), (True, [1000., 1200.])]:
        case = model(frequencies)
        rows = []
        for i, (_, z) in enumerate(reference(n, frequencies)):
            iw = 2j*np.pi*frequencies[i]
            for j, window in enumerate(case["exposure"]["windows_s"]):
                for p, channel in enumerate(("near", "far")):
                    if far_only and not held and not p:
                        continue
                    start, stop = np.array(window[2*p:2*p+2]) + p*OFFSET - LAG
                    avg = z[p]*(np.exp(iw*stop)-np.exp(iw*start))/(iw*(stop-start))
                    rows.append(dict(path=f"samples/{i}/exposures/{j}/{channel}_m",
                                     value=float(avg.real), sigma=1.e-8))
        runs.append(dict(name="check" if held else "fit", holdout=held, model=case,
                         observations=rows, bindings={"delays/0/delay_s": "lag",
                                                      "exposure/far_offset_s": "offset"}))
    return dict(source=f"Synthetic Q2 hex n={n}, no noise, assumed independent 10 nm scales",
                initial=dict(lag=50.e-6, offset=80.e-6), experiments=runs, diagnose_null=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hex", type=int, default=2)
    parser.add_argument("--far-only", action="store_true")
    args = parser.parse_args()
    print(json.dumps(study(args.hex, args.far_only), allow_nan=False))
