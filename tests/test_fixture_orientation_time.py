import unittest
from unittest.mock import patch

from benchmarks.fixture_dynamic_cross import cross


def sample(source, n, *args, **kwargs):
    flip = source["reverse_z"]
    x = 20+(-1 if flip else 1)/n
    return dict(**source, steps=n, mean_nrad=x, dynamic_exposure=dict(mean_nrad=x),
                history=[dict(tilt_nrad=20.), dict(tilt_nrad=x, residual_W=0., reaction_N=1.,
                         dynamic=dict(changed=0, switched=0, interior_excursions=0,
                                      stop_N=1., residual_N=0.))], defect={"status": "outside"})


class Orientation(unittest.TestCase):
    @patch("benchmarks.fixture_dynamic_cross.transient", side_effect=sample)
    @patch("benchmarks.fixture_dynamic_cross.study")
    def test_flip_and_margins(self, study, transient):
        study.side_effect = lambda method, a, b, c, d, **kw: dict(
            thermal=(a, b), mechanical=(c, d), reverse_z=kw["reverse_z"])
        result = cross("orientation", steps=2, limit_nrad=20., cut_order=12,
                       impulse_depth=5, defect_tolerance_N=1.e-8)
        self.assertEqual(result["sample_comparison"], "unresolved")
        self.assertEqual(result["signed_margin_nrad"]["both"], -.25)
        self.assertEqual(result["changes"]["interaction"]["mean_nrad"], .5)
        self.assertEqual(result["rows"]["space"]["defect"]["status"], "outside")
        self.assertEqual(study.call_args.kwargs["cut_order"], 12)
        self.assertEqual(transient.call_args.kwargs["impulse_depth"], 5)
        self.assertEqual(cross("orientation", limit_nrad=18.)["sample_comparison"], "above")
        self.assertEqual(cross("orientation", limit_nrad=21.)["sample_comparison"], "unresolved")
        study.side_effect = [dict(unresolved="equilibrium", history=[1]),
                             dict(thermal=(1,1), mechanical=(1,1), reverse_z=True)]
        failed = cross("orientation", limit_nrad=20.)
        self.assertNotIn("sample_comparison", failed)
        self.assertEqual(failed["rows"]["base"]["source"]["history"], [1])
        self.assertIn("mean_nrad", failed["rows"]["both"])
