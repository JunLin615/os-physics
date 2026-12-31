import json
import unittest

import numpy as np
from scipy.optimize import root

from os_physics import solid_loop


class SolidLoop(unittest.TestCase):
    def test_nonlinear_bodies(self):
        result = solid_loop.solve(**solid_loop.example())
        json.dumps(result, allow_nan=False)
        self.assertEqual(result["times_s"], [0., .5, 1., 2.])
        np.testing.assert_allclose(result["heaters"][0]["applied_W"], [[2, 1], [0, 0]])
        np.testing.assert_allclose(result["patch_area_m2"], np.array([1, .5, .5, 1, 1, 1, 1])*1e-4)
        self.assertAlmostEqual(result["totals"]["input_J"], 3.)
        self.assertAlmostEqual(result["totals"]["imbalance_J"], 0., places=9)

        # Independent six-volume balances in kelvin above 300 K.
        # 3 g per upper cell and cp=500+10*rise. Lower cells and liquid
        # each have 1 J/K. A 1000 Pa drop gives capacity rate 1 W/K.
        old = np.zeros(6)
        for i, (dt, on, bath) in enumerate(((.5, 1, 0), (.5, 1, -1), (1, 0, -1))):
            def balance(x, flux=False):
                a, b, c, l, r, f = x
                kl, kr = 7.5+.25*l, 22.5+.75*r
                left = 1e-4/(.0015+.005/kl)
                right = 1e-4/(.0015+.005/kr)
                lateral = 1e-4*(l-r)/(.0075/kl+.0075/kr)
                q1 = left*(l-a)
                q2 = .5*left*(l-b)
                q3 = .5*right*(r-b)
                q4 = right*(r-c)
                out = .1*(a+b+c-3*f)
                if flux:
                    return [q1+q2+q3+q4, out]
                change = (x-old)/dt
                change[3:5] *= 1.5+.015*(x[3:5]+old[3:5])
                return change + [.1*(2*a-b-f)-q1, .1*(3*b-a-c-f)-q2-q3,
                                 .1*(2*c-b-f)-q4, lateral+q1+q2-2*on,
                                 q3+q4-lateral-on, f-bath-out]

            answer = root(balance, old, tol=1e-11)
            self.assertTrue(answer.success)
            np.testing.assert_allclose(result["history_K"][i+1], answer.x+300, rtol=0, atol=1e-9)
            np.testing.assert_allclose(result["steps"][i]["thermal"]["surface_W"],
                                       balance(answer.x, True), rtol=0, atol=1e-9)
            old = answer.x

    def test_partial_contact_and_reversed_heat(self):
        job = solid_loop.example()
        job["bodies"]["plate"]["grid"]["origin_m"][0] = .005
        job["heaters"] = []
        job["bodies"]["plate"]["initial_K"] = [299., 299.]
        job["jackets"][0]["window_m"] = [[.005, 0], [.015, .01]]
        result = solid_loop.solve(**job)
        self.assertAlmostEqual(result["surfaces"][0]["area_m2"], .00025)
        self.assertAlmostEqual(result["surfaces"][1]["area_m2"], .0001)
        self.assertLess(result["steps"][0]["thermal"]["surface_W"][0], 0.)
        self.assertAlmostEqual(result["totals"]["imbalance_J"], 0., places=8)

    def test_bad_inputs(self):
        job = solid_loop.example()
        with self.assertRaisesRegex(ValueError, "unresolved"):
            solid_loop.solve(**job, max_iterations=1)
        with self.assertRaisesRegex(ValueError, "overlapping"):
            solid_loop.solve(**dict(job, jackets=job["jackets"]*2))
        job["heaters"][0]["window_m"][1][0] = .04
        with self.assertRaisesRegex(ValueError, "covered"):
            solid_loop.solve(**job)
        job["heaters"] = []
        job["bodies"]["plate"]["grid"]["origin_m"][2] = .02
        with self.assertRaisesRegex(ValueError, "coincident"):
            solid_loop.solve(**job)
        job["interfaces"] = []
        job["bodies"]["plate"]["initial_K"][0] = 311
        with self.assertRaisesRegex(ValueError, "outside"):
            solid_loop.solve(**job)

    def test_restart(self):
        from pathlib import Path
        from tempfile import TemporaryDirectory
        job = solid_loop.example()
        job["cooling"]["branches"][0]["inertance_Pa_s2_m3"] = 2e9
        whole = solid_loop.solve(**job)
        with TemporaryDirectory() as root:
            path = Path(root)/"run"
            def run(**options):
                return solid_loop.stream(path, job, source="synthetic", revision="local", **options)
            self.assertEqual(run(time_budget_s=0)["journal_steps"], 1)
            first = run(resume=True, budget=1)
            self.assertEqual(first["temperature_K"], whole["history_K"][1])
            final = run(resume=True)
            self.assertEqual(final["advanced"], 2)
            self.assertEqual(final["bodies"], whole["bodies"])
            self.assertEqual(final["totals"], whole["totals"])
            for i in range(1, 4):
                saved = json.loads((path/f"step-{i:09d}"/"row.json").read_text())
                self.assertEqual(saved["step"], whole["steps"][i-1])
            self.assertEqual(run(resume=True)["advanced"], 0)
            job["heaters"][0]["power_W"][0] += 1
            with self.assertRaisesRegex(ValueError, "changed"):
                run(resume=True)


class TriangleHeat(unittest.TestCase):
    def test_inclined(self):
        job = solid_loop.example()
        vertices = [[0,0,.01],[.03,0,.02],[0,.01,.01]]
        job["heaters"] = [dict(body="plate", vertices_m=vertices, power_W=[4,0])]
        result = solid_loop.solve(**job)
        row = result["heaters"][0]
        np.testing.assert_allclose(row["applied_W"], [[3,1],[0,0]])
        self.assertAlmostEqual(sum(row["area_m2"]), .005*np.hypot(.03,.01))
        self.assertAlmostEqual(result["totals"]["input_J"],4)
        # The same two material volumes with these total heat rates.
        job["heaters"] = [dict(face=["plate","z+"], window_m=[[x,0],[x+.015,.01]],
                               power_W=[p,0]) for x,p in ((0,3),(.015,1))]
        np.testing.assert_allclose(solid_loop.solve(**job)["history_K"],result["history_K"],
                                   rtol=0,atol=1e-10)

    def test_internal_face(self):
        job = solid_loop.example()
        v = [[.015,0,.01],[.015,0,.02],[.015,.01,.01]]
        job["heaters"] = [dict(body="plate",vertices_m=v,power_W=[1,2])]
        result = solid_loop.solve(**job)
        self.assertEqual(result["heaters"][0]["nodes"],[4])
        self.assertAlmostEqual(result["totals"]["input_J"],3)
        v[1][2] = .021
        with self.assertRaisesRegex(ValueError,"covered"):
            solid_loop.solve(**job)


class FacetedJacket(unittest.TestCase):
    def test_folded_sheet(self):
        from pathlib import Path
        job = json.loads((Path(__file__).parents[1]/"studies/faceted_jacket.json").read_text())
        r = solid_loop.solve(**job)
        # Each half has the same slopes in absolute value, covering the base once.
        area = 1e-4*np.sqrt(1+.3**2+.9**2)
        for row in r["surfaces"][1:]:
            self.assertAlmostEqual(row["area_m2"], 1.5*area)
        for i, step in enumerate(r["steps"]):
            t = np.array(r["history_K"][i+1])
            watts = 2000*area*(t[:3]-t[-1]).sum()
            heat = step["thermal"]
            self.assertAlmostEqual(sum(heat["surface_W"][1:]), watts)
            dt = r["times_s"][i+1]-r["times_s"][i]
            self.assertAlmostEqual((t[-1]-r["history_K"][i][-1])/dt,
                                   watts+(300 if i == 0 else 299)-t[-1])
            for pair, a, q in list(zip(r["patch_nodes"], r["patch_area_m2"], heat["patch_W"]))[4:]:
                self.assertAlmostEqual(q, 2000*a*(t[pair[0]]-t[pair[1]]))
