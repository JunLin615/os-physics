from unittest import TestCase

import numpy as np
from os_physics import solve


class ThermalSparse(TestCase):
    def test_dense_incidence_reference(self):
        # Repeated edges, one thermostat, nonuniform capacity, variable load
        # and a change of time step. Assemble a dense graph Laplacian.
        links = [[0,1,2], [1,2,1.5], [0,1,.25], [2,3,3], [2,0,1], [1,3,.5]]
        times = [0, .5, 1, 1.25, 1.5]
        extra = [[1, 0, 0, 0], [0, 2, 0, 0], [0, 0, 0, 3], [0, 0, 0, 0]]
        cap = np.array([4., 8., 1., 0.])
        base = np.array([.2, .4, .6, 0])
        initial = [300, 305, 298, 295]
        case = dict(kind="thermal", links=links, fixed_K={"3": 295}, power_W=base.tolist(),
                    times_s=times, capacity_J_K=cap.tolist(), initial_K=initial,
                    extra_power_W=extra, convection=[[1, 2, 300]])
        r = solve(case)
        B = np.array([np.eye(4)[i]-np.eye(4)[j] for i, j, _ in links])
        K = B.T @ np.diag([g for i, j, g in links]) @ B + np.diag([0, 2, 0, 0])
        history = [initial]
        for dt, step in zip(np.diff(times), extra):
            A = K + np.diag(cap/dt)
            load = base + step + cap*history[-1]/dt + [0, 600, 0, 0]
            A[3] = [0, 0, 0, 1]
            load[3] = 295
            history.append(np.linalg.solve(A, load))
        np.testing.assert_allclose(r["history_K"], history, rtol=0, atol=1e-11)
        self.assertEqual(r["factorizations"], 2)

    def test_nonlinear_updates(self):
        r = solve(dict(kind="thermal", power_W=[20], radiation=[[0, .8, .01, 300]],
                       times_s=[0, 10, 20], initial_K=[300], capacity_J_K=[1]))
        self.assertGreater(r["factorizations"], 2)
        for row in r["intervals"]:
            self.assertLess(abs(row["imbalance_J"]), 1e-7)
        with self.assertRaisesRegex(ValueError, "nonpositive conductance"):
            solve(dict(kind="thermal", links=[[0, 1, 1, -.1, 250]],
                       fixed_K={"1": 300}, power_W=[1, 0]))
