import json
from math import exp
from pathlib import Path
from unittest import TestCase

import numpy as np
from os_physics import solve


class AssemblyPulse(TestCase):
    def setUp(self):
        path = Path(__file__).parents[1]/"examples/assembly-pulse.json"
        self.case = json.loads(path.read_text())

    def test_backward_euler_and_pose(self):
        # Each node has C=1/6000 J/K and each branch G=1/60 W/K.
        # At dt=C/G the error relative to steady state halves per step.
        r = solve(self.case)
        np.testing.assert_allclose(r["capacity_J_K"], np.full(4, 1/6000))
        np.testing.assert_allclose(np.array(r["history_K"])[:, 1], [300, 322.5, 311.25])
        first, second = r["intervals"]
        self.assertAlmostEqual(first["input_J"], .01)
        self.assertAlmostEqual(first["sink_J"], .00625)
        self.assertAlmostEqual(second["stored_J"], -.001875)
        self.assertLess(max(abs(row["imbalance_J"]) for row in r["intervals"]), 1e-14)
        self.assertAlmostEqual(r["sink_W"][0], .1875)
        self.assertAlmostEqual(r["balance_W"], 0)
        poses = r["pose_history"]
        self.assertEqual(poses[-1]["pose"], r["pose"])
        # Thermal strain uses the mean rise of 22.5/4 at the first step.
        # The observed centroid is 1/3 mm along x and y.
        np.testing.assert_allclose(poses[1]["pose"]["translation_m"], [3.75e-8]*2+[0], atol=1e-15)

    def test_refine_to_exponential(self):
        def error(n):
            r = solve(dict(self.case, times_s=np.linspace(0, .01, n+1).tolist(),
                           power_scale=None, pose_indices=[]))
            return abs(r["temperature_K"][1] - (300 + 45*(1-exp(-1))))
        self.assertLess(error(80), .52*error(40))
        self.assertLess(error(80), .11)

    def test_insulated(self):
        r = solve(dict(self.case, fixed_K={}))
        self.assertAlmostEqual(sum(row["stored_J"] for row in r["intervals"]), .01)
        self.assertEqual(r["sink_W"], [0]*4)

    def test_bad_schedule(self):
        for change in (dict(initial_K=[290]*4), dict(times_s=[0, 1, 1]),
                       dict(power_scale=[1, -1]), dict(capacity_J_m3K=[0]),
                       dict(pose_indices=[3]), dict(times_s=None)):
            with self.subTest(change=change), self.assertRaises(ValueError):
                solve(dict(self.case, **change))

    def test_affine_capacity(self):
        # At the only heated free node, C(T)/C0=1+0.02*(T-300).
        # With dt=C0/G the first step satisfies 2*dT+.01*dT^2=45.
        law = dict(reference_K=[300], slope_J_m3K2=[80000], range_K=[[280, 350]])
        result = solve(dict(self.case, capacity_law=law))
        rise = np.sqrt(14500)-100
        self.assertAlmostEqual(result["history_K"][1][1], 300+rise)
        self.assertAlmostEqual(result["intervals"][0]["stored_J"], (rise+.01*rise**2)/6000)
        end = result["temperature_K"][1]-300
        self.assertAlmostEqual(sum(r["stored_J"] for r in result["intervals"]),
                               (end+.01*end**2)/6000)
        self.assertAlmostEqual(result["capacity_J_K"][1], (1+.02*end)/6000)
        for limits in ([[280, 310]], [[250, 350]], [[301, 350]]):
            with self.assertRaisesRegex(ValueError, "capacity|Newton"):
                solve(dict(self.case, capacity_law=dict(law, range_K=limits)))

    def test_combined_storage(self):
        from benchmarks.enthalpy import combined
        model = combined()
        result = solve(model)
        case = result["case"]
        fields = result["fields"]
        self.assertEqual(solve(case)["history_K"], fields["history_K"])
        cells = np.array(case["structure"]["tetrahedra"])
        ids = np.array(case["structure"]["material_ids"])
        # Integrate the nodal enthalpy primitive separately on equal-volume cells.
        def energy(t):
            d = np.asarray(t)[cells]-300
            return np.where(ids[:, None] == 0, d+.005*d*d, 2.2*d-.01*d*d).sum()/(48*4)

        initial, final = map(energy, (fields["history_K"][0], fields["temperature_K"]))
        self.assertAlmostEqual(final-initial, sum(r["stored_J"] for r in fields["intervals"]))
        self.assertLess(max(abs(r["imbalance_J"]) for r in fields["intervals"]), 1e-10)

    def test_storage_control(self):
        from benchmarks.storage_reference import reference
        from benchmarks.enthalpy import combined
        control = reference(80)
        np.testing.assert_allclose(reference(40), control, atol=.001, rtol=0)
        model = combined()
        model["thermal"].update(times_s=np.linspace(0, 20, 33).tolist(),
                                power_scale=[1]*16+[0]*16, pose_indices=[])
        t = solve(model)["fields"]["thermometers"]["offset"]["history_K"]
        np.testing.assert_allclose(np.asarray(t)[[16, -1]], control, atol=.28, rtol=0)
