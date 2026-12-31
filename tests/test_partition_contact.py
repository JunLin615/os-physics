import unittest
import json
import subprocess
import sys

import numpy as np

from os_physics import project, partition_contact


def case():
    mesh = dict(frame="bench", faces=dict(top=[[0,1,2]],base=[[5,6,7]]),
        nodes_m=[[0,0,0],[1,0,0],[0,1,0],[0,0,.5],[0,0,1],
                 [0,0,-.01],[1,0,-.01],[0,1,-.01],[0,0,-1]],
        tetrahedra=[[0,1,2,3],[3,1,2,4],[5,7,6,8]],
        cell_bodies=["bar","bar","seat"],cell_regions=["A","B","C"])
    fields, fill = {}, {}
    for body, m, t, ids in (("bar","A",302,[0,1,2,3]),("bar","B",306,[1,2,3,4]),
                             ("seat","C",300,[5,6,7,8])):
        fields.setdefault(body,{})[m] = dict(nodes=ids,temperature_K=[t]*4,displacement_m=[[0]*3]*4)
        fill.setdefault(body,{})[m] = dict(temperature_K=t,displacement_m=[0]*3)
    fixed = list(range(27))
    skins = dict(bar="top",seat="base")
    pair = dict(source="bar",target="seat",search_m=.05,h_W_m2K=2,kn_Pa_m=1e5,
                friction=dict(mu=.2,heat_to_source=.3,kt_Pa_m=1e5))
    follower = dict(skins=skins,pairs=[pair],
        expected=partition_contact.registration(mesh,fixed=fixed,skins=skins),
        translations_m=[dict(bar=[0,0,-.011]),dict(bar=[.005,0,-.011])])
    advance = dict(source="synthetic",substeps=2,conductivity_W_mK=dict(A=1,B=2,C=3),
        interfaces=[dict(sides=[["bar","A"],["bar","B"]],W_m2K=2)],
        material={m:dict(E_Pa=1e7,nu=.25,alpha_per_K=1e-5) for m in "ABC"},
        fixed=fixed,follower=follower)
    return dict(reference=mesh,reference_K=300,fields=fields,capacity_J_m3K=dict(A=24,B=48,C=72),
                edits=[dict(rebuilt=mesh,time_s=0,fill=fill),
                       dict(rebuilt=mesh,time_s=1,fill=fill,advance=advance)])


class Exterior(unittest.TestCase):
    def test_energy(self):
        job = case()
        r = project.run(job,"partition_history")
        interval = r["history"][1]["interval"]
        self.assertEqual(r,json.loads(subprocess.check_output(
            [sys.executable,"-m","os_physics","--analysis","partition_history","-"],
            input=json.dumps(job).encode())))
        # 100 Pa * 1/2 m², tangential limit 20 Pa, elastic travel 0.2 mm.
        np.testing.assert_allclose(interval["contact_steps"][1]["contact"]["bodies"]["bar"]["force_N"],
                                   [-10,0,50],atol=1e-10)
        self.assertAlmostEqual(interval["contact_J"],10*.0048)
        self.assertAlmostEqual(r["totals"]["intervening_J"],10*.0048)
        self.assertGreater(interval["materials"]["seat"]["C"]["stored_J"],.7*10*.0048)
        self.assertLess(interval["interfaces"][0]["left_to_right_J"],0)
        for group in interval["materials"].values():
            for m in group.values():
                self.assertAlmostEqual(m["imbalance_J"],0.)

    def test_motion(self):
        job = case()
        step = job["edits"][1]["advance"]
        f = step["follower"]
        step["fixed"].remove(2)
        f["expected"] = partition_contact.registration(job["reference"],fixed=step["fixed"],skins=f["skins"])
        r = project.run(job,"partition_history")["history"][1]["interval"]
        for row in r["contact_steps"]:
            self.assertGreater(row["iterations"],1)
            self.assertLess(row["residual_N"],1e-7)
            self.assertLess(row["residual_W"],1e-9)
            mean = row["structure"]["displacement_m"][0][2]/3
            self.assertAlmostEqual(row["contact"]["bodies"]["bar"]["force_N"][2],5e4*(.001-mean),4)
        job["reference"]["nodes_m"][4][2] += .001
        with self.assertRaisesRegex(ValueError,"registration"):
            project.run(job,"partition_history")
