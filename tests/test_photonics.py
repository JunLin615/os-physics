import json
from pathlib import Path
from unittest import TestCase
from os_physics import solve
from os_physics.photonics import with_beam


class Exchange(TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/assembly.json").read_text())
        band = dict(incident_W=2, reflected_W=.25, transmitted_W=.75, absorbed_W=1, uncovered_W=0)
        self.beam = dict(input=dict(task="beam"), result=dict(heat=self.case["absorption"],
                         centroid_m=[.00075,0,0], bands=dict(test=band), balance_error_W=0))

    def test_import(self):
        out = solve(with_beam(self.case, self.beam))
        self.assertAlmostEqual(out["temperature_K"][1],405)
        self.assertAlmostEqual(out["projection"]["mapped_W"],1)
        self.assertNotIn("metadata", self.case)

    def test_mismatch(self):
        for key,value in (("centroid_m",[0,0,0]),("balance_error_W",.001),("heat",None)):
            bad = dict(self.beam, result=dict(self.beam["result"], **{key:value}))
            with self.assertRaises(ValueError):
                with_beam(self.case,bad)

    def test_balanced_but_wrong_band_or_location(self):
        rows = self.case["absorption"]
        rays = [dict(point_m=x, power_W=1, band=name)
                for x, name in zip(rows["points_m"], ("a","b"))]
        self.beam["input"]["rays"] = rays
        self.beam["result"]["bands"] = {
            r["band"]: dict(incident_W=1, absorbed_W=w, reflected_W=0, transmitted_W=1-w,
                            uncovered_W=0) for r,w in zip(rays, rows["power_W"])}
        out = with_beam(self.case, self.beam)
        self.assertEqual(out["metadata"]["optical_audit"]["max_position_error_m"], 0.)
        rays[0]["band"], rays[1]["band"] = "b", "a"
        with self.assertRaisesRegex(ValueError, "absorbed watts"):
            with_beam(self.case, self.beam)
        rays[0]["point_m"] = [.001,0,0]
        with self.assertRaisesRegex(ValueError, "locations"):
            with_beam(self.case, self.beam)

    def test_legacy_scope_and_vector_shape(self):
        out = with_beam(self.case, self.beam)
        self.assertEqual(out["metadata"]["optical_audit"]["scope"], "aggregate")
        self.beam["result"]["heat"]["power_W"] = [[.25], [.75]]
        with self.assertRaisesRegex(ValueError, "point powers"):
            with_beam(self.case, self.beam)

    def test_details_detect_spatial_swap_at_fixed_centroid(self):
        # Equal and opposite outer/central transfers leave total, first
        # moment and band sums unchanged. Only the detailed rows separate them.
        points = [[0, 0, 0], [.0005, 0, 0], [.001, 0, 0]]
        rays = [dict(point_m=x, power_W=1, band="a") for x in points]
        samples = [dict(R=.25, T=.75-a, A=a) for a in [.25, .5, .25]]
        band = dict(incident_W=3, reflected_W=.75, transmitted_W=1.25,
                    absorbed_W=1, uncovered_W=0)
        heat = dict(self.case["absorption"], points_m=points, power_W=[.25, .5, .25])
        self.beam["input"]["rays"] = rays
        result = self.beam["result"]
        result.update(samples=samples, bands=dict(a=band), heat=heat, centroid_m=points[1])
        audit = with_beam(self.case, self.beam)["metadata"]["optical_audit"]
        self.assertEqual(audit["film_samples"], dict(count=3, max_error_W=0.))
        heat["power_W"] = [.375, .25, .375]
        with self.assertRaisesRegex(ValueError, "sample 0"):
            with_beam(self.case, self.beam)
        result["samples"] = None
        self.assertNotIn("film_samples", with_beam(self.case, self.beam)["metadata"]["optical_audit"])
        heat["power_W"] = [.25, .5, .25]
        for bad in ([], [None]*3, [dict(R=.1, T=.65, A=float("nan"))]*3):
            result["samples"] = bad
            with self.assertRaises(ValueError):
                with_beam(self.case, self.beam)
        result["samples"] = samples
        band.update(reflected_W=1, transmitted_W=1)
        with self.assertRaisesRegex(ValueError, "exit powers"):
            with_beam(self.case, self.beam)

    def test_timed_heat(self):
        import math
        from os_physics.photonics import beam_events
        eye = [[int(i == j) for j in range(4)] for i in range(4)]
        settings = dict(equivalent_s=[2., 1.], offsets_s=[0., .5], duration_s=1.,
                        capacity_J_K=eye, conductance_W_K=eye,
                        initial_rise_K=[0.]*4, source="synthetic")
        self.beam["result"]["heat"]["points_m"][0] = [.0005, 0., 0.]
        self.beam["result"]["centroid_m"][0] = .000875
        r = solve(beam_events(self.case, self.beam, **settings))
        self.assertEqual(r["metadata"]["beam_events"]["absorbed_J"], 1.25)
        y = r["history"][0]["end_rise_K"]
        self.assertAlmostEqual(y[0], .25/math.e)
        self.assertAlmostEqual(y[1], .25/math.e+.75*math.exp(-.5))
        for kw in (dict(offsets_s=[0.]), dict(equivalent_s=[1., -1.]), dict(source="")):
            with self.assertRaises(ValueError):
                beam_events(self.case, self.beam, **dict(settings, **kw))
        with self.assertRaisesRegex(ValueError, "uncovered"):
            beam_events(dict(self.case, triangles=[[0, 2, 3]]), self.beam, **settings)

    def test_finite_ray_history(self):
        from math import exp
        from os_physics.photonics import beam_events
        eye = [[int(i == j) for j in range(4)] for i in range(4)]
        settings = dict(equivalent_s=[2., 1.], offsets_s=[.25, .75], duration_s=1.,
                        capacity_J_K=eye, conductance_W_K=eye, initial_rise_K=[0.]*4,
                        support_s=[[0., .5], [.5, 1.]], max_rate_per_s=[4., 4.],
                        source="synthetic")
        data = beam_events(self.case, self.beam, **settings)
        ranges = solve(data)["history"][0]["end_range_K"]
        for (lo, hi), t, q in zip(ranges[:2], [.25, .75], [.5, .75]):
            def heat(a, b):
                return 4*q*(exp(t+b-1)-exp(t+a-1))
            self.assertAlmostEqual(lo, heat(-.125, .125))
            self.assertAlmostEqual(hi, heat(-.25, -.125)+heat(.125, .25))
        for kw in (dict(max_rate_per_s=[0, 1]), dict(max_rate_per_s=[1, 4]),
                   dict(support_s=None), dict(support_s=[[0, .2], [.5, 1]])):
            with self.assertRaises(ValueError):
                beam_events(self.case, self.beam, **dict(settings, **kw))
