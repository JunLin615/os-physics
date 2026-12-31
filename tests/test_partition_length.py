import unittest

import numpy as np

from os_physics import project
from test_partition_reseed import refined, cut


def bounded(budget=16):
    job = refined(cut(),0)
    job["edits"][1]["advance"]["follower"]["front_seed"] = dict(edge_m=.6,budget=budget)
    return job


class Length(unittest.TestCase):
    def test_reseed(self):
        rows = project.run(bounded(),"partition_history")["history"]
        # sqrt(2)/4 and sqrt(1.25)/2 respectively. Preserving only the
        # original level would subdivide the smaller receiver twice.
        for row,expected in zip(rows[1:],[np.sqrt(2)/4,np.sqrt(1.25)/2]):
            h = row["skin_history"]
            self.assertEqual(h["front_seed"]["edge_m"],.6)
            tri = np.asarray(h["patches"]["bar"]["reference_m"][0])
            points = np.asarray(h["state"]["panels"]["bar"][0]) @ tri
            longest = np.linalg.norm(points-np.roll(points,1,axis=1),axis=2).max()
            self.assertAlmostEqual(longest,expected,12)

    def test_budget(self):
        with self.assertRaisesRegex(ValueError,"budget exceeded"):
            project.run(bounded(15),"partition_history")
