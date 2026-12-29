"""Separate a linear readout drift from damped shear motion."""
import argparse
import json

import numpy as np

from os_physics.modal_design import solve
if __package__:
    from .window_noise import case
else:
    from window_noise import case


def drift():
    data = case(.8)
    data["source"] = "Synthetic shear pair with two zero errors and linear drifts"
    mid = np.mean(data["ringdown"]["windows_s"], axis=1)
    for name, slope in zip(("x", "y"), (4.e-7, -2.e-7)):
        data["readings_m"][name] = (data["readings_m"][name]+mid*slope).tolist()
    data["fit_baseline"] = "linear"
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", action="store_true")
    data = drift()
    if parser.parse_args().emit:
        print(json.dumps(data))
    else:
        for trend in (None, "constant", "linear"):
            row = solve(**dict(data, fit_baseline=trend))["layouts"]["pair"]
            errors = row["fit"]["channels"]["sum"]["error_m"]
            print(json.dumps(dict(trend=trend, noise=row["noise_rms_m_sqrt_kg"],
                                  peak_holdout_m=max(map(abs, errors)))))
