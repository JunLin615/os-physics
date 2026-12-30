import unittest

from benchmarks.feedback_stack import setup
from os_physics.feedback import iterate


class FilmExpansion(unittest.TestCase):
    def test_per_layer(self):
        case, beam, law = setup(45., 2)
        law.update(thickness_expansion_per_K=[1e-4, -2e-4])

        def constant(requests):
            out = []
            for req in requests:
                ray, = req["rays"]
                incident = ray["power_W"]
                q = incident*.2
                point = ray["point_m"]
                heat = dict(frame="bench", source="synthetic", points_m=[point], power_W=[q], total_W=q)
                band = dict(incident_W=incident, reflected_W=incident-q, transmitted_W=0,
                            absorbed_W=q, uncovered_W=0)
                result = dict(heat=heat, centroid_m=point, balance_error_W=0, bands=dict(green=band))
                out.append(dict(input=req, result=result))
            return out

        out = iterate(case, beam, constant, relaxation=1., **law)
        for row, rise in zip(out["calculations"], [12., 21.], strict=True):
            cap, base = row["input"]["stack"]["layers"]
            self.assertAlmostEqual(cap["thickness_nm"], 105*(1+1.e-4*rise))
            self.assertAlmostEqual(base["thickness_nm"], 80*(1-2.e-4*rise))
        self.assertEqual([r["thickness_nm"] for r in beam["stack"]["layers"]], [105, 80])
        for alpha in ([0.], [0., float("nan")], [0., -.1]):
            law.update(thickness_expansion_per_K=alpha)
            with self.assertRaisesRegex(ValueError, "thickness"):
                iterate(case, beam, constant, **law)
