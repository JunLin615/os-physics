"""Common temporal autocorrelation across ringdown readout channels."""
import argparse
import json

import numpy as np

from os_physics.modal_design import solve
if __package__:
    from .sensor_reconstruction import study
else:
    from sensor_reconstruction import study


def case(rho):
    data = study()
    index = np.arange(len(data["ringdown"]["windows_s"]))
    data["window_correlation"] = (rho**abs(index[:, None]-index)).tolist()
    cov = np.eye(4)
    cov[0, 2] = cov[2, 0] = .4
    data["noise_m2"]["covariance"] = (cov*1.e-18).tolist()
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", action="store_true")
    if parser.parse_args().emit:
        print(json.dumps(case(.8)))
    else:
        for rho in (0., .4, .8):
            fit = solve(**case(rho))["layouts"]["pair"]["fit"]
            print(json.dumps(dict(rho=rho, residual=fit["whitened_residual_squared"],
                                  holdout_std_m=fit["channels"]["sum"]["error_std_m"][0])))
