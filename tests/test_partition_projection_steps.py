import unittest

from test_partition_projection import traverse
from test_partition_paths import crossing
from test_partition_windows import interval
from os_physics import partition_contact


def sweep():
    job = traverse()
    f = job["edits"][1]["advance"]["follower"]
    f.update(projection_step_s=1e-12,release_heat=True)
    f["pairs"][0]["friction"]["wear_m3_J"] = 1e-7
    return job


class ProjectionSteps(unittest.TestCase):
    def test_pass(self):
        r = interval(sweep())
        steps = r["contact_steps"]
        self.assertEqual(r["substeps"],5)
        self.assertEqual(r["projection_windows"]["collapsed_spans"],0)
        # Three widths 1/3, 5/6, 5/6 m at 2 m/s, spring travel .2 mm each.
        self.assertAlmostEqual(sum(s["dt_s"]*s["contact"]["bodies"]["bar"]["force_N"][2]
                                   for s in steps),100/6,delta=1e-10)
        slip = 20/6*(2-3*.0002)
        self.assertAlmostEqual(r["contact_J"],slip+.001,10)
        self.assertAlmostEqual(r["released_J"],.001,11)
        self.assertAlmostEqual(r["imbalance_J"],0.,10)
        self.assertGreater(r["materials"]["seat"]["C"]["stored_J"],.7*r["contact_J"])
        end = steps[-1]
        self.assertEqual(end["contact"]["unmapped_m2"],.5)
        self.assertFalse(end["state"]["anchors"])
        self.assertAlmostEqual(sum(v for _,(_,v) in end["state"]["wear"]),slip*1e-7,15)

    def test_jump(self):
        job = crossing()
        f = job["edits"][1]["advance"]["follower"]
        del f["opening_time_s"],f["opening_scan"]
        f.update(projection_windows=True,projection_step_s=1e-12,split=False)
        f["translations_m"][-1]["other"][2] = .007
        r = interval(job)
        steps = r["contact_steps"]
        i = next(i for i,s in enumerate(steps) if abs(s["elapsed_s"]-2.3/3)<1e-12)
        before,after = [s["contact"] for s in steps[i:i+2]]
        self.assertGreater(after["released_J"],0.)
        for a,b in zip(before["samples"],after["samples"]):
            self.assertEqual((a["target"],b["target"]),("seat","other"))
            self.assertEqual(b["transport"],"entry")
            self.assertAlmostEqual(a["window"]["gap_m"][1],-.0001)
            self.assertAlmostEqual(b["window"]["gap_m"][0],-.0001)
        self.assertAlmostEqual(sum(s["contact"]["normal_impulse_Ns"] for s in steps),
                               r["projection_windows"]["normal_impulse_Ns"],10)

    def test_held(self):
        job = sweep()
        a = job["edits"][1]["advance"]
        f = a["follower"]
        f["load_changes"] = [dict(time_s=.5,cell_power_W=[0.,0.,3.])]
        f["expected"] = partition_contact.registration(job["reference"],fixed=a["fixed"],
            skins=f["skins"],load_changes=f["load_changes"])
        r = interval(job)
        self.assertAlmostEqual(r["input_J"],1.5)
        self.assertAlmostEqual(r["imbalance_J"],0.,10)
        self.assertIn(.5,[s["elapsed_s"] for s in r["contact_steps"]])

    def test_opt_in(self):
        job = sweep()
        del job["edits"][1]["advance"]["follower"]["projection_windows"]
        with self.assertRaisesRegex(ValueError,"requires projection_windows"):
            interval(job)
