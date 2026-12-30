import json
import unittest

import numpy as np

from benchmarks.shoe_checkpoint import compare
from benchmarks.shoe_solid import case
from os_physics import surface_contact


class Checkpoint(unittest.TestCase):
    def test_transient(self):
        rows = compare(2, 1, 4)
        self.assertEqual(rows[12]["closed_m2"], 0.)
        self.assertGreater(rows[16]["closed_m2"], 0.)
        for row in rows:
            for k, err in row["errors"].items():
                tol = 1e-5 if k.endswith("Pa") else 1e-10 if k.endswith("K") else 1e-16
                self.assertLess(err, tol, k)

    def setUp(self):
        self.data = case(1, 1, 1)
        self.data.pop("thermal")
        self.data["patches"][0].pop("bath_K")
        self.data["patches"][0].pop("slope_W_KN")
        self.data.pop("friction_heat_to_faces")
        self.data["structure"]["delta_K"] = [6.]*8
        self.data["steps"] = [dict(support_m=[[0., 1e-6, 0.]])]
        self.check = dict(pair="A-B", axes=[[0., 1., 0.], [0., 0., -1.]])
        run = surface_contact.solve(**self.data, checkpoint=self.check)
        self.saved = json.loads(json.dumps(run["checkpoint"]))
        self.check.update(previous=self.saved, axes=[[0., .6, .8], [0., .8, -.6]])

    def test_anchor_matters(self):
        self.data["steps"] = [dict(support_m=[[0., .95e-6, 0.]])]
        r = surface_contact.solve(**self.data, checkpoint=self.check)["history"][0]
        cold = surface_contact.solve(**self.data)["history"][0]
        self.assertGreater(np.max(abs(np.array(r["shear_Pa"])-cold["shear_Pa"])), 1e4)
        self.assertAlmostEqual(sum(r["slip_work_J"]), 0., delta=1e-16)
        self.assertGreater(sum(cold["slip_work_J"]), 1e-7)

    def test_incompatible(self):
        for args in (dict(pair="A-C"), dict(axes=[[0., 1., 0.], [0., 0., 1.]]),
                     dict(previous=dict(self.saved, temperature_K=[300.]*8)),
                     dict(previous=dict(self.saved, sample_m=[[0., 0., 0.]]*24))):
            with self.assertRaises(ValueError):
                surface_contact.solve(**self.data, checkpoint=dict(self.check, **args))
        self.data["patches"][0]["interior_level"] = 0
        with self.assertRaisesRegex(ValueError, "sample count"):
            surface_contact.solve(**self.data, checkpoint=self.check)
