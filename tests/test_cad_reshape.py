import json
import subprocess
import sys
import unittest

import numpy as np

from os_physics import cad_shared


def tetra(x=0., material="Al"):
    return dict(frame="lab", nodes_m=[[x,0,0],[x+1,0,0],[x,1,0],[x,0,1]],
                tetrahedra=[[0,1,2,3]], faces={}, cell_regions=[material],
                cell_bodies=["part"], regions={"part":material}, step_sha256="synthetic")


class Reshape(unittest.TestCase):
    def setUp(self):
        self.job = dict(reference=tetra(), rebuilt=tetra(.5), temperature_K=[300,308,300,300],
                        capacity_J_m3K=dict(Al=48, Cu=96), added_K=dict(part=299), reference_K=300)

    def test_cut_fill(self):
        row = cad_shared.reshape(**self.job)
        # Intersection has edge 1/2, centroid x=5/8 and capacity 1 J/K.
        for key, expected in dict(before_J=16, removed_J=11, retained_J=5,
                                  added_J=-7, after_J=-2, imbalance_J=0,
                                  removed_m3=7/48, added_m3=7/48).items():
            self.assertAlmostEqual(row[key], expected)
        # New +x basis is x-.5. Under this weight mean x in overlap is .7.
        self.assertAlmostEqual(row["initial_K"][1], 299+(1+8*.7)/16)
        self.assertEqual(json.loads(subprocess.check_output(
            [sys.executable, "-m", "os_physics.cad_reshape", "-"],
            input=json.dumps(self.job).encode())), row)

    def test_replace(self):
        for new in (tetra(1.), tetra(material="Cu")):
            row = cad_shared.reshape(**dict(self.job, rebuilt=new))
            self.assertEqual(row["retained_J"], 0.)
            self.assertAlmostEqual(row["removed_J"], 16.)
            self.assertAlmostEqual(row["added_J"], -self.job["capacity_J_m3K"][new["regions"]["part"]]/6)
            np.testing.assert_allclose(row["initial_K"], 299.)

    def test_reject(self):
        for change in (dict(added_K={}), dict(added_K={"part":0}),
                       dict(rebuilt=dict(tetra(), frame="elsewhere"))):
            with self.assertRaises(ValueError):
                cad_shared.reshape(**dict(self.job, **change))
