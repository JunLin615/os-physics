"""Power and phase of synthetic synchronous support records."""
import argparse
import json
from pathlib import Path

import numpy as np
from os_physics import solve


def case():
    model = json.loads((Path(__file__).resolve().parents[1]/"examples/support_random.json").read_text())
    inputs = model["cross_spectrum"]["inputs"]
    inputs[1].pop("delay_s")
    phase = 2*np.pi*8*np.arange(256)/64
    record = dict(source="Synthetic 8 Hz quadrature, synchronous, 100 nm peak per input",
                  dt_s=1/64, segment_samples=64, overlap_samples=32, window="boxcar",
                  remove_mean=True, displacement_m=dict(right=(1.e-7*np.sin(phase)).tolist(),
                                                       left=(1.e-7*np.cos(phase)).tolist()))
    model["cross_spectrum"] = dict(inputs=inputs, record=record)
    return model


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    data = case()
    if args.emit:
        print(json.dumps(data))
    else:
        for window in ("boxcar", "hann"):
            data["cross_spectrum"]["record"]["window"] = window
            for n in (64, 128, 256):
                data["cross_spectrum"]["record"]["segment_samples"] = n
                result = solve(data)
                print(json.dumps(dict(window=window, n=n, input_W=result["input_W"],
                                      rms_rad=result["exposures"][0]["linear_rms_rad"])))
