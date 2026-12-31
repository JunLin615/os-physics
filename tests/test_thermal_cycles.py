import unittest

import numpy as np

from os_physics import bench, examples


class Cycles(unittest.TestCase):
    def test_path(self):
        c = examples.load("analysis/thermal_cycles")
        r = bench.solve(**dict(c, missing_s=[603]))
        h = r["mount"]["result"]["history"]
        rows = r["repetition"]["rows"]
        self.assertEqual(len(h), 55)
        self.assertEqual([x["input_J"] for x in rows], [30]*3)
        self.assertEqual([x["end_s"] for x in rows], [601, 1201, 1801])
        self.assertEqual(r["phases"]["warm"]["samples"][0]["time_s"], 1201)
        self.assertEqual(len(c["assembly"]["stages"]), 19)
        self.assertEqual(rows[1]["previous"]["paired"], 18)
        self.assertGreater(rows[1]["previous"]["max_delta_K"], .4)
        self.assertGreater(rows[2]["slip_work_J"], 0)
        np.testing.assert_allclose(sum(np.array(x["anchor_change_m"]) for x in rows),
                                   rows[-1]["anchor_from_seating_m"], atol=1e-20)
        self.assertAlmostEqual(sum(x["slip_work_J"] for x in rows),
                               h[-1]["resultants"][0]["cumulative_slip_work_J"]
                               - h[0]["resultants"][0]["cumulative_slip_work_J"], places=16)

    def test_extension_does_not_erase_deadline(self):
        c = dict(bench.example(False, 2000), cycles=2, missing_s=[1201], max_extensions=2)
        r = bench.solve(**c)
        self.assertEqual(r["repetition"]["unconfirmed_cycles"], [2])
        self.assertEqual(r["repetition"]["failed_cycles"], [])
        self.assertEqual(r["repetition"]["unconfirmed_fraction"], .5)
        self.assertEqual(r["phases"]["cool"]["status"], "settled")
        self.assertEqual(r["end_s"], 1321)

    def test_count(self):
        with self.assertRaisesRegex(ValueError, "cycles"):
            bench.solve(**bench.example(), cycles=True)

    def test_paired_risk(self):
        r = examples.solve("workflow/bench_risk")["steps"]["risk"]["fields"]
        for effect in r["comparison"]["effects"]:
            self.assertEqual(effect["exceed_a"], 1.)
            self.assertEqual(effect["exceed_b"], .25)
            self.assertEqual(effect["recovered"], .75)
