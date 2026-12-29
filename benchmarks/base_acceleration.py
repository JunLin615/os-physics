"""Two synthetic accelerometers, gravity bias, and a low-frequency disturbance."""
import argparse
import json
from pathlib import Path

import numpy as np
from os_physics import solve


def case(low=4.):
    path = Path(__file__).resolve().parents[1]/"examples/support_random.json"
    model = json.loads(path.read_text())
    inputs = model["cross_spectrum"]["inputs"]
    inputs[1].pop("delay_s")
    t = np.arange(256)/64
    a = -(2*np.pi*8)**2*1.e-7
    bias = 9.81+2.e-5*np.sin(2*np.pi*t)
    accel = dict(right=(bias+a*np.sin(16*np.pi*t)).tolist(),
                 left=(bias+a*np.cos(16*np.pi*t)).tolist())
    record = dict(source="Synthetic biased quadrature accelerometers with 1 Hz disturbance",
                  dt_s=1/64, segment_samples=64, overlap_samples=32, window="boxcar",
                  remove_mean=True, acceleration_m_s2=accel, integration_band_Hz=[low, 24.],
                  segment_influence=True)
    model["cross_spectrum"] = dict(inputs=inputs, record=record)
    return model


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", action="store_true")
    if parser.parse_args().emit:
        print(json.dumps(case()))
    else:
        for low in (1., 4.):
            out = solve(case(low))
            print(json.dumps(dict(low_Hz=low, rms_rad=out["exposures"][0]["linear_rms_rad"],
                                  power_W=out["input_W"], rms_m=np.sqrt(
                                      out["record_spectrum"]["spectral_mean_square_m2"]).tolist())))
