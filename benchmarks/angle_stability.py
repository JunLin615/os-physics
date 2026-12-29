"""Synchronous aliasing, mean angle error and adjacent-block repeatability."""
import argparse
import json

import numpy as np
from os_physics import solve


def setup(rate):
    n = 512
    t = np.arange(n)/2048
    tone = 1.e-7*np.cos(2*np.pi*512*t)+2.e-8*np.cos(2*np.pi*64*t)
    sampling = dict(sample_rate_Hz=rate, lag_samples=[0], average_counts=[1, 2, 4, 8])
    record = dict(source="Synthetic 512 and 64 Hz stationary lines", dt_s=1/2048,
                  displacement_m=dict(near=tone.tolist()), segment_samples=n,
                  overlap_samples=0, window="boxcar", remove_mean=True)
    channel = dict(name="near", transfer=[[0, 1, 0, 0, 0], [1024, 1, 0, 0, 0]])
    return dict(kind="shutter", frame="bench", source="unit near transfer", baseline_m=.1,
                windows_s=[[0, .00025]*2],
                cross_spectrum=dict(inputs=[channel], record=record, sampling=sampling))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(setup(512.)))
    else:
        for rate in (512., 500.):
            print(json.dumps(dict(rate=rate, averages=solve(setup(rate))["sampling"]["averages"])))
