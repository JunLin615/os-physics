import unittest

import numpy as np

from benchmarks.sensor_reconstruction import study
from os_physics.modal_design import solve


def paired(rho):
    data = study()
    data["channels"]["sum"] = data["channels"]["x"]
    data["ringdown"]["windows_s"] = data["ringdown"]["windows_s"][:2]
    data["readings_m"] = {k: v[:2] for k, v in data["readings_m"].items()}
    data["window_correlation"] = [[1., rho], [rho, 1.]]
    # Two windows exactly determine each shear coordinate and velocity.
    cov = np.eye(4)*.05**2
    cov[0, 2] = cov[2, 0] = np.nextafter(cov[0, 0], 0.)
    data["noise_m2"]["covariance"] = cov.tolist()
    return data, np.sqrt(2*(cov[0, 0]-cov[0, 2]))


class RingContrast(unittest.TestCase):
    def test_duplicate_direction_independent_floor(self):
        for rho in (0., .8, -.6):
            data, expected = paired(rho)
            fit = solve(**data)["layouts"]["pair"]["fit"]["channels"]
            np.testing.assert_allclose(fit["sum"]["error_std_m"], expected, rtol=1e-11)
            self.assertLess(max(fit["x"]["error_std_m"]), 1e-14)

    def test_independent_windows(self):
        data, expected = paired(0.)
        del data["window_correlation"]
        fit = solve(**data)["layouts"]["pair"]["fit"]["channels"]
        np.testing.assert_allclose(fit["sum"]["error_std_m"], expected, rtol=1e-11)
