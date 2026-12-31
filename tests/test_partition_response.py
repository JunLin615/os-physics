import unittest

import numpy as np

from os_physics import partition_response,project
from test_partition_contact import case
from test_partition_gauges import shell_job
from test_partition_joint import joint_job,last


def opening(z):
    j = case()
    a = j["edits"][1]["advance"]
    a["substeps"] = 3
    f = a["follower"]
    f.update(release_heat=True,joint=dict(step_m=1e-7,step_K=.001))
    f["translations_m"].append(dict(bar=[.01,0,z]))
    return j


def shell(x):
    j = shell_job()
    for edit in j["edits"][1:]:
        edit["advance"]["follower"]["joint"] = dict(step_m=1e-7,step_K=.001)
    j["edits"][1]["advance"]["follower"]["translations_m"][1]["bar"][0] += x
    return j


def run(job,h):
    return partition_response.solve(nominal=job(0.),plus=job(h),minus=job(-h),step=h)["steps"]


class Response(unittest.TestCase):
    def test_open(self):
        row = run(opening,1e-7)[-1]
        self.assertEqual(len(row["linear_openings"]),3)
        for event in row["linear_openings"]:
            self.assertAlmostEqual(event["elapsed_s"],2/3+.001/.011/3,12)
            self.assertAlmostEqual(event["derivative_s"],-.001/.011**2/3,8)
        self.assertAlmostEqual(row["nominal"]["released_J"],.001,12)

    def test_branch(self):
        with self.assertRaisesRegex(ValueError,"branch"):
            run(opening,.0105)

    def test_edited(self):
        h = 1.e-6
        report = run(shell,h)
        # Independent full equilibrium with the staggered solver.
        def independent(x):
            j = shell(x)
            for e in j["edits"][1:]:
                e["advance"]["follower"].pop("joint")
            steps = project.run(j,"partition_history")["history"][2]["interval"]["contact_steps"]
            loss = steps[0]["skin_transfer"]["bar"]["discarded_J"]
            return np.r_[loss,np.ravel(steps[-1]["structure"]["reaction_N"])]
        observed = (independent(h)-independent(-h))/(2*h)
        self.assertGreater(abs(observed[0]),1.e-5)
        self.assertAlmostEqual(report[2]["transfer_derivative"]["bar"]["discarded_J"],observed[0],10)
        np.testing.assert_allclose(np.ravel(report[-1]["derivative"]["reaction_N"]),
                                   observed[1:],rtol=1e-5,atol=1.e-7)

    def test_dynamic(self):
        h = .001
        def dynamic(x):
            j = joint_job(x,False)
            f = j["edits"][1]["advance"]["follower"]
            f["translations_m"][0]["bar"][2] += x*1.e-5
            return j
        row = run(dynamic,h)[-1]
        def reaction(x):
            j = dynamic(x)
            j["edits"][1]["advance"]["follower"].pop("joint")
            return np.asarray(last(j)["structure"]["reaction_N"])
        observed = (reaction(h)-reaction(-h))/(2*h)
        np.testing.assert_allclose(row["derivative"]["reaction_N"],observed,rtol=1.e-5,atol=1.e-7)
