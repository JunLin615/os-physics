import unittest
import numpy as np

from os_physics import partition_contact, project
from test_partition_spin import spin, turn
from test_partition_relax import relax


def schedule(j):
    a = j["edits"][1]["advance"]
    f = a["follower"]
    force = np.zeros((9,3))
    force[0,2] = 5.
    f["load_changes"] = [dict(time_s=.125,cell_power_W=[2,0,0]),
                         dict(time_s=.25,loads_N=force.tolist()),
                         dict(time_s=.5,cell_power_W=[0,3,0]),
                         dict(time_s=.875,loads_N=(0*force).tolist(),cell_power_W=[0]*3)]
    f["expected"] = partition_contact.registration(j["reference"],fixed=a["fixed"],
        skins=f["skins"],load_changes=f["load_changes"])
    return f


class Clock(unittest.TestCase):
    def test_motion(self):
        j = spin()
        f = schedule(j)
        f.update(start_m=dict(bar=[0,0,-.011]),
                 translations_m=[dict(bar=[0,0,-.0109]),dict(bar=[0,0,-.0108])],
                 supports=dict(all=j["edits"][1]["advance"]["fixed"]))
        row = project.run(j,"partition_history")["history"][1]["interval"]
        self.assertEqual(row["substeps"],5)
        self.assertAlmostEqual(row["materials"]["bar"]["A"]["input_J"],.75)
        self.assertAlmostEqual(row["materials"]["bar"]["B"]["input_J"],1.125)
        steps = row["contact_steps"]
        self.assertEqual([s["elapsed_s"] for s in steps],[.125,.25,.5,.875,1.])
        for s in steps:
            r = s["structure"]
            np.testing.assert_allclose(r["rotations"]["bar"],turn(.2*s["elapsed_s"]),atol=1e-13)
            self.assertAlmostEqual(r["work"]["imbalance_J"],0.,10)
        self.assertAlmostEqual(sum(s["structure"]["work"]["applied_J"] for s in steps),
                               5.*.0002*(.875-.25),12)
        self.assertAlmostEqual(row["work"]["constraint_J"],row["work"]["support_J"]["all"])
        self.assertGreater(row["contact_J"],0.)
        self.assertAlmostEqual(row["imbalance_J"],0.,9)
        self.assertAlmostEqual(sum(s["contact"]["slip_work_J"] for s in steps),row["contact_J"],10)
        f["load_changes"][1]["loads_N"][1][2] = 2.
        with self.assertRaisesRegex(ValueError,"registration"):
            project.run(j,"partition_history")

    def test_maxwell(self):
        j = relax()
        f = schedule(j)
        row = project.run(j,"partition_history")["history"][1]["interval"]
        r = 1.
        for s in row["contact_steps"]:
            r /= 1+s["dt_s"]/.5
            self.assertAlmostEqual(s["constitutive"][0]["stress_Pa"][0],-1200*(.25+.75*r),9)
        self.assertAlmostEqual(row["imbalance_J"],0.,9)
        f["load_changes"][2]["time_s"] = .25
        with self.assertRaisesRegex(ValueError,"ordered"):
            project.run(j,"partition_history")
