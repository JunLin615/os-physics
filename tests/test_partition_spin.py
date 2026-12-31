from copy import deepcopy
import unittest

import numpy as np

from os_physics import partition_contact, project
from test_partition_contact import case
from test_partition_memory import memory


def turn(a):
    c,s = np.cos(a),np.sin(a)
    return [[c,-s,0],[s,c,0],[0,0,1]]


def spin():
    j = case()
    memory(dict(fields=j["fields"],fill=j["edits"][0]["fill"]))
    for group in j["fields"].values():
        for v in group.values():
            v["memory"].update(velocity_m_s=[[0]*3]*4,eigenstrain=[[0]*6])
    a = j["edits"][1]["advance"]
    for m in a["material"].values():
        m.update(rho_kg_m3=1200,alpha_per_K=0.)
    f = a["follower"]
    f.pop("translations_m")
    f.update(start_rotations={},rotations=[dict(bar=turn(x)) for x in (.1,.2)],carry=True)
    second = deepcopy(j["edits"][1])
    second["time_s"] = 2.
    g = second["advance"]["follower"]
    g.pop("start_rotations")
    g["rotations"] = [dict(bar=turn(x)) for x in (.3,.4)]
    j["edits"].append(second)
    return j


class Spin(unittest.TestCase):
    def test_drive(self):
        j = spin()
        a = j["edits"][1]["advance"]
        j["edits"][1]["energy"] = dict(material=a["material"],rotations=dict(bar=turn(.2)),
                                      previous_rotations=dict(bar=turn(.1)),rotation_dt_s=.5)
        x = np.asarray(j["reference"]["nodes_m"])[:5]
        history = project.run(j,"partition_history")["history"]
        energy = history[1]["materials"]["bar"]["A"]["energy"]["kinetic"]
        # Polar mass moment of each tetrahedron is 100*(1+1)/10.
        self.assertAlmostEqual(energy["before_J"],.5*20*(2*np.sin(.05)/.5)**2)
        self.assertAlmostEqual(energy["projection_loss_J"],0.)
        old = np.zeros_like(x)
        for k,s in enumerate(s for h in history[1:] for s in h["interval"]["contact_steps"]):
            r = s["structure"]
            v = x @ (np.array(turn((k+1)*.1))-turn(k*.1)).T/.5
            np.testing.assert_allclose(r["absolute_velocity_m_s"][:5],v,atol=1e-13)
            mass = np.zeros((5,5))
            for ids in j["reference"]["tetrahedra"][:2]:
                mass[np.ix_(ids,ids)] += 100*(1+np.eye(4))/20
            np.testing.assert_allclose(r["world_reaction_N"][:5],mass @ (v-old)/.5,atol=1e-10)
            self.assertAlmostEqual(r["work"]["imbalance_J"],0.,10)
            old = v
        a["follower"]["rotations"][0]["bar"][2][2] = -1
        with self.assertRaisesRegex(ValueError,"proper"):
            project.run(j,"partition_history")

    def test_free(self):
        j = spin()
        for step in j["edits"][1:]:
            a = step["advance"]
            f = a["follower"]
            a["fixed"] = []
            f["expected"] = partition_contact.registration(j["reference"],fixed=[],skins=f["skins"])
            for m in a["material"].values():
                m["E_Pa"] = 1.e-6
        r = project.run(j,"partition_history")["history"][-1]["interval"]["structure"]
        np.testing.assert_allclose(r["current_m"],j["reference"]["nodes_m"],atol=1e-8)
        self.assertAlmostEqual(r["work"]["imbalance_J"],0.,10)

    def test_common_turn(self):
        j = case()
        f = j["edits"][1]["advance"]["follower"]
        f.update(rotations=[dict(bar=turn(x),seat=turn(x)) for x in (.1,.2)],
                 translations_m=[dict(bar=[0,0,-.011])]*2)
        r = project.run(j,"partition_history")["history"][1]["interval"]
        self.assertAlmostEqual(r["contact_J"],0.,12)
        np.testing.assert_allclose(np.sum(r["structure"]["reaction_N"][:5],axis=0),[0,0,-50],atol=1e-10)
