"""Asynchronous ADC sensitivity of a nominal two-channel shear fit."""
import json

import numpy as np

from benchmarks.sensor_reconstruction import study
from os_physics.modal_design import solve


def case(bits=53):
    data = study()
    ticks = np.arange(8)**2
    corr = 1.-2.**-bits*abs(ticks[:, None]-ticks)
    fine = np.linspace(0., .08, 81).tolist()
    coarse = np.linspace(0., .08, 21).tolist()
    clocks = dict.fromkeys(data["channels"], fine)
    clocks["y"] = coarse
    params = dict(frequency_scale=1., damping_ratio=.02,
                  sample_std_m=dict(x=1.e-9, y=2.e-9),
                  sample_skew_s=dict(x=.0002, y=.0004),
                  channel_jitter_s=dict(x=.0001, y=.0002), jitter_correlation=.8)
    data.update(window_correlation=corr.tolist(), fit_baseline="constant", omitted_ratio=0.,
                parameter_cases=dict(common=dict(params, sample_times_s=fine),
                                     mixed=dict(params, sample_times_s=clocks)))
    return data


if __name__ == "__main__":
    for bits in (20, 35, 53):
        row = solve(**case(bits))["layouts"]["pair"]
        print(json.dumps(dict(bits=bits, bias=row["parameter_bias"]), allow_nan=False))
