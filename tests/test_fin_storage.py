import json
from pathlib import Path
import unittest

import numpy as np
from scipy.linalg import expm

from os_physics import solve


class Lead(unittest.TestCase):
    def setUp(self):
        self.a = json.loads((Path(__file__).parents[1]/"examples/fin_storage.json").read_text())
        self.p = self.a["probes"][0]

    def test_return_and_energy(self):
        r = solve(self.a)
        w = r["probes"][0]
        self.assertLess(w["lead_J"][2],-.003)
        self.assertGreater(w["lead_tip_J"][2],.005)
        self.assertLess(w["contact_J"][2],-.009)
        for a in [w["lead_residual_J"],w["residual_J"],r["rod_residual_J"]]:
            np.testing.assert_allclose(a,0.,atol=1e-12)
        total = (np.array(w["lead_storage_J"])+w["lead_tip_J"]+w["lead_side_J"]
                 +r["side_J"]+r["rod_storage_J"]+.004*np.diff(w["bead_K"]))
        np.testing.assert_allclose(total,[.2,0.,0.,0.,0.,0.],atol=1e-12)

    def test_continuum(self):
        # Full contact closes the rod mean independently of axial modes.
        a = dict(self.a,kind="fin_gate",times_s=[0,2],power_W=[.1])
        del a["cells"],self.p["lead_cells"]
        t = self.a["times_s"]
        a["windows_s"] = list(map(list,zip(t,t[1:])))
        target = np.array([w["mean_K"][0] for w in solve(a)["windows"]])
        previous = 1.
        for n in (8,16,32):
            self.p["lead_cells"] = n
            error = max(abs(target-solve(self.a)["probes"][0]["exposure_K"]))
            self.assertLess(error,previous/3)
            previous = error
        self.assertLess(previous,.0021)

    def test_mixed_probes(self):
        self.p["lead_cells"] = 1
        other = dict(self.p,lead_capacity_J_K=.01,lead_cells=2)
        self.a["probes"].extend([dict(self.p,lead_capacity_J_K=0.,lead_cells=None),other])
        result = solve(self.a)["probes"]
        for w in result:
            np.testing.assert_allclose(w["lead_residual_J"],0.,atol=1e-12)
            np.testing.assert_allclose(w["residual_J"],0.,atol=1e-12)
        self.assertNotIn("lead_mean_K",result[1])
        self.assertAlmostEqual(result[1]["lead_J"][0]/result[1]["lead_tip_J"][0],
                               np.cosh(np.sqrt(.5)))

    def test_single_wire_cell(self):
        self.p["lead_cells"] = 1
        r = solve(self.a)["probes"][0]
        matrix = [[-1.,.5,0.,5.],[2.5,-3.,.5,0.],[0.,2/30,-4.5/30,0.],[0.]*4]
        x = expm(2*np.array(matrix))[:,3]
        self.assertAlmostEqual(r["bead_K"][1],x[1])
        self.assertAlmostEqual(r["lead_mean_K"][1],x[2])

    def test_invalid(self):
        for change in (dict(lead_cells=0),dict(lead_cells=1.5),dict(lead_W_K=0),
                       dict(lead_side_W_K=-1),dict(lead_capacity_J_K=0)):
            with self.assertRaises(ValueError):
                solve(dict(self.a,probes=[dict(self.p,**change)]))
