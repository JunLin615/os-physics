import unittest

import numpy as np

from benchmarks.window_async import case
from os_physics.modal_design import solve, _jitter_gram


class SharedTicks(unittest.TestCase):
    def test_common_limit(self):
        data = case()
        params = data["parameter_cases"]
        for p in params.values():
            p["shared_jitter_s"] = .00005
            p["sample_skew_s"].update(sum=.0001, difference=.0001)
        mixed = params["mixed"]
        times = mixed["sample_times_s"]
        mixed["shared_ticks"] = {k: list(range(0, 81, 4 if k == "y" else 1)) for k in times}
        result = solve(**data)["layouts"]["pair"]["parameter_bias"]
        self.assertGreater(result["mixed"]["jitter_gain"], 0.)
        times["y"] = times["x"]
        mixed["shared_ticks"]["y"] = list(range(81))
        result = solve(**data)["layouts"]["pair"]["parameter_bias"]
        self.assertAlmostEqual(result["mixed"]["jitter_gain"], result["common"]["jitter_gain"], places=14)
        mixed["shared_ticks"]["y"][1] = 0
        with self.assertRaisesRegex(ValueError, "shared_ticks"):
            solve(**data)

    def test_full_covariance(self):
        # First channel uses shared ticks 0 and 3. Second uses 0, 1 and 3.
        rho = -.6
        master = (3, [[0, 2], [0, 1, 2]], np.array([rho, rho**2]),
                  [np.array([rho**3]), np.array([rho, rho**2])])
        weights = [np.eye(2), np.array([[1., 0., 0.], [0., .5, .5]])]
        local = [np.array([rho]), np.array([rho, rho])]
        terms = [(np.ones((n, 1, 2)), None, np.ones((n, 1, 2))) for n in (2, 3)]
        sensitivity = np.array([[[1.], [2.]], [[-2.], [6.]]])
        gram = _jitter_gram([0, 1], sensitivity, weights, terms, np.ones((1, 2)),
                            np.array([0]), np.array([], int), 0., local, master)
        def covariance(t):
            return rho**abs(np.subtract.outer(t, t))
        c = covariance([0, 1, 3])
        value = [3, 3, 1] @ c @ [3, 3, 1]
        value += [1, -2] @ (covariance([0, 3])*covariance([0, 1])) @ [1, -2]
        value += [2, 3, 3] @ (c*covariance([0, 1, 2])) @ [2, 3, 3]
        np.testing.assert_allclose(gram, np.full((2, 2), value))
