import json
from pathlib import Path
import unittest

import numpy as np

from os_physics.project import record, replay, run


class AreaExposure(unittest.TestCase):
    def setUp(self):
        self.data = json.loads((Path(__file__).resolve().parents[1]/"studies"/"area_history.json").read_text())

    def test_temporal_cancellation(self):
        a,b = run(self.data, "area_history")["sensors"]
        self.assertEqual(a["mean_m"], 0.)
        self.assertAlmostEqual(a["temporal_std_m"]*1e9, np.sqrt(3))
        self.assertAlmostEqual(b["mean_m"]*1e9, 7/3)
        self.assertAlmostEqual(b["temporal_std_m"]*1e9, np.sqrt(11)/3)

    def test_biquadratic_clipping(self):
        x = np.array([0., .2, .4, .7, 1.])
        y = np.array([-1., 0., 1.])
        f = (y[:,None]**2+1)*(x[None,:]**2)
        self.data.update(x_edges_m=[0,.4,1], y_edges_m=[-1,1], order=2,
                         displacement_m=np.array([f, f, f]).tolist(),
                         sensors=[dict(bounds_m=[.25,.75,-.5,.5], corners=[0,0,0,1], window_s=[0,.003])])
        r, = run(self.data, "area_history")["sensors"]
        # E[u]=2/3, E[u²]=1/2 for a normalized linear ramp on [0,1].
        self.assertAlmostEqual(r["mean_m"], (.25**2+.25*2/3+.25/2)*(1+1/12))
        self.assertAlmostEqual(r["temporal_std_m"], 0.)

    def test_saved(self):
        data = record(self.data, analysis="area_history", source="synthetic", revision="test",
                      readings={"sensors/1/mean_m":dict(absolute=0, unit="m")})
        self.assertTrue(replay(data)["within"])

    def test_invalid(self):
        for bad in (dict(order=2), dict(frame=" "), dict(times_s=[0.,1.,1.]),
                    dict(sensors=[dict(bounds_m=[0,.021,0,.01], window_s=[0,.001])]),
                    dict(sensors=[dict(bounds_m=[0,.02,0,.01], window_s=[0,.004])])):
            with self.assertRaises(ValueError):
                run(dict(self.data, **bad), "area_history")
