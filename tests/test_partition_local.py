from copy import deepcopy
import json
import subprocess
import sys
import unittest

import numpy as np

from os_physics import partition_edit, project
from test_partition_edit import mesh
from test_partition_wear import history, drive


def local():
    part = mesh(.5,"A")
    field = dict(nodes=list(range(5)),temperature_K=[302]*5,
        displacement_m=[[0,0,0]]*5,memory=dict(velocity_m_s=[[.01,0,0]]*5,
        eigenstrain=[[1e-4,0,0,0,0,0]]*2, internal=dict(age_s=[6,7])))
    fill = dict(temperature_K=305,displacement_m=[0,0,0],
        memory=dict(velocity_m_s=[0,0,0],eigenstrain=[0]*6,internal=dict(age_s=0)))
    return dict(reference=part,rebuilt=mesh(.75,"A"),fields=dict(bar=dict(A=field)),
        fill=dict(bar=dict(A=fill)),capacity_J_m3K=dict(A=24),reference_K=300,
        replace_cells=[1],energy=dict(material=dict(A=dict(E_Pa=1e7,nu=.25,rho_kg_m3=1200))),
        points={k:dict(point_m=[0,0,z],body="bar",material="A")
                for k,z in [("old",.6),("new",.8)]})


class Replace(unittest.TestCase):
    def test_projection(self):
        job = local()
        r = partition_edit.solve(**job)
        self.assertEqual(json.loads(subprocess.check_output(
            [sys.executable,"-m","os_physics.partition_edit","-"],input=json.dumps(job).encode())),r)
        for k,v in dict(before_J=8,removed_J=2,added_J=5,retained_J=6,
                        after_J=11,imbalance_J=0,removed_m3=1/24).items():
            self.assertAlmostEqual(r["totals"][k],v)
        self.assertEqual(r["lineage"]["old"]["status"],"retained")
        self.assertEqual(r["lineage"]["new"]["status"],"replaced")
        self.assertEqual(r["lineage"]["old"]["after"]["cell"],0)
        a = r["fields"]["bar"]["A"]
        np.testing.assert_allclose(a["temperature_K"],[302,302.75,302.75,302.75,305])
        np.testing.assert_allclose(a["memory"]["internal"]["age_s"],[6+1/3,0])
        np.testing.assert_allclose(np.array(a["memory"]["eigenstrain"])[:,0],[1e-4,0])
        row = r["materials"]["bar"]["A"]
        self.assertAlmostEqual(row["energy"]["kinetic"]["removed_J"],.5*1200*.01**2/24)
        self.assertAlmostEqual(row["energy"]["equilibrium"]["removed_J"],.5*1.2e7*1e-8/24)
        self.assertGreater(row["energy"]["kinetic"]["projection_loss_J"],0)
        self.assertEqual(row["replace_cells"],[1])
        job["points"]["new"]["point_m"] = [0,0,.75]
        with self.assertRaisesRegex(ValueError,"ambiguous point"):
            partition_edit.solve(**job)
        for wrong in ([True],[1,1],[-1],[2],[]):
            with self.assertRaisesRegex(ValueError,"replace_cells"):
                partition_edit.solve(**dict(job,replace_cells=wrong))

    def test_skin(self):
        j = history()
        step = j["edits"][1]
        step.pop("retreat")
        step.update(rebuilt=j["reference"],replace_cells=[0])
        second = deepcopy(step)
        second.pop("replace_cells")
        second["time_s"] = 2.
        f = second["advance"]["follower"]
        f.pop("start_m")
        f.pop("start_rotations")
        drive(second,j["reference"],2)
        j["edits"].append(second)
        row = project.run(j,"partition_history")["history"][2]
        report = row["interval"]["contact_steps"][0]["skin_transfer"]["bar"]
        self.assertGreater(report["wear"]["removed"]["wear_m3"],0)
        self.assertEqual(report["spring_after_J"],0)
        self.assertEqual(sum(report["heat"]["retained"].values()),0)
