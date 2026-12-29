import json
import unittest

import numpy as np

from benchmarks.shoe_history import request
from os_physics.stop_starts import compare


class Point(unittest.TestCase):
    def test_interpolation(self):
        data = request(5.04)
        del data["watch_node"]
        data.update(watch_point=dict(point_m=[.02, .0049, .0037], tolerance_m=1e-10))
        data["model"]["times_s"] = [0., .5, 1.]
        data["model"]["stop_feedback"]["bath_K"] = [290., 320.]
        r = compare(**data)
        json.dumps(r, allow_nan=False)
        level = r["levels"][0]
        np.testing.assert_allclose(level["weights"], [.02, .61, .37], atol=1e-14)
        self.assertAlmostEqual(level["attempts"][0]["trials"][0]["start_Pa"], 464168.83, places=2)
        self.assertEqual([e["entering"] for e in level["events"]], [False, True])
        self.assertEqual(r["changes"][0]["events"]["status"], "paired")

    def test_location_checks(self):
        data = request()
        data.update(watch_point=dict(point_m=[.021, .0049, .0037], tolerance_m=1e-10))
        with self.assertRaisesRegex(ValueError, "choose"):
            compare(**data)
        del data["watch_node"]
        with self.assertRaisesRegex(ValueError, "outside"):
            compare(**data)
