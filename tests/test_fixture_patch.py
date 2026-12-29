import unittest

import numpy as np

from benchmarks.fixture_patch import case
from os_physics.project import run


class FixturePatch(unittest.TestCase):
    def test_matched_laws(self):
        uniform, local = case(False), case(True)
        self.assertEqual(uniform["model"],local["model"])
        self.assertAlmostEqual(uniform["slope_W_m2K_N"]*16e-6,local["slope_W_m2K_Pa"])
        lumped = run(uniform,"stop_bath")
        patch = run(local,"stop_patch")
        def tilt(row):
            a = row["result"]["anchors"]
            return (a["left"]["mean_displacement_m"][2]-a["right"]["mean_displacement_m"][2])/.008
        self.assertLess(tilt(lumped),0.)
        self.assertGreater(tilt(patch),0.)
        # Reconstruct each temperature from physical xy coordinates and
        # triangle corners, without reading the assembled thermal matrix.
        data = patch["result"]
        fields = data["fields"]
        x = np.asarray(data["case"]["structure"]["nodes_m"])
        t = np.asarray(fields["temperature_K"])
        shoe = data["anchors"]["shoe"]
        points = np.array(patch["points_m"])
        values = []
        for triangle, block in zip(shoe["triangles"],np.split(points,len(shoe["triangles"]))):
            xy = x[triangle,:2]
            coeff = np.linalg.solve(np.column_stack((xy,np.ones(3))),t[triangle])
            values.extend(block[:,:2]@coeff[:2]+coeff[2])
        w = np.array(patch["area_weights_m2"])
        p = np.array(patch["pressure_Pa"])
        h = 2500.+.4*p
        self.assertAlmostEqual(w@h,16e-6*(2500.+25000.*patch["compression_N"]))
        self.assertAlmostEqual(w@(h*(np.array(values)-299.)),patch["heat_W"])
        self.assertAlmostEqual(w[p>0].sum(),shoe["stop_resultant"]["active_area_m2"],places=13)
        self.assertLess(abs(fields["balance_W"]),1e-9)
