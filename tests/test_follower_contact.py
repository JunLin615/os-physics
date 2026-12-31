import json
from pathlib import Path
import unittest

import numpy as np
from scipy.spatial.transform import Rotation

from os_physics.follower_contact import solve


def job():
    return json.loads((Path(__file__).parents[1]/"studies/follower_contact.json").read_text())


class Follower(unittest.TestCase):
    def test_exchange(self):
        a,b = solve(**job())["history"]
        for row,force,power,area in ((a,[10.,0.,5.],-.25,1e-4),(b,[0.,0.,5.],.1,5e-5)):
            shoe = row["bodies"]["shoe"]
            np.testing.assert_allclose(shoe["force_N"],force,atol=1e-12)
            self.assertAlmostEqual(shoe["heat_W"],power)
            self.assertAlmostEqual(row["closed_m2"],area)
            for residual in row["residual"].values():
                np.testing.assert_allclose(residual,0.,atol=1e-12)
        self.assertEqual([s["target"] for s in b["samples"]],["insert"]*3+["side"]*3)
        self.assertEqual([s["changed_body"] for s in b["samples"]],[True]*3+[False]*3)

    def test_rigid_motion(self):
        data = job()
        r = Rotation.from_rotvec([.7,-.3,.4]).as_matrix()
        t = [.05,.06,-.1]
        for step in data["steps"]:
            for body in step.values():
                body["nodes_m"] = (body["nodes_m"] @ r.T+t).tolist()
        row = solve(**data)["history"][0]
        force = r @ [10.,0.,5.]
        np.testing.assert_allclose(row["bodies"]["shoe"]["force_N"],force,atol=1e-10)
        moment = r @ [1/60,13/60,-1/30]+np.cross(t,force)
        np.testing.assert_allclose(row["bodies"]["shoe"]["moment_Nm"],moment,atol=1e-10)
        self.assertAlmostEqual(row["bodies"]["shoe"]["heat_W"],-.25)

    def test_tilt(self):
        data = job()
        # Linear overclosure 10–40 µm along x. Integrate p and x*p on inclined area.
        data["steps"][0]["shoe"]["nodes_m"][1][2] = -4e-5
        a = solve(**data)["history"][0]
        base = a["bodies"]["base"]
        area = 5e-5*np.sqrt(1+.003**2)
        self.assertAlmostEqual(base["force_N"][2],-area*2e5)
        self.assertAlmostEqual(base["moment_Nm"][1],area*.01*1e5*(1/3+3/6))
        self.assertAlmostEqual(base["heat_W"],area*10*300)
        np.testing.assert_allclose(a["residual"]["moment_Nm"],0.,atol=1e-13)

    def test_unmapped_and_duplicate(self):
        data = job()
        data["pairs"][0]["search_m"] = 1e-6
        self.assertAlmostEqual(solve(**data)["history"][0]["unmapped_m2"],5e-5)
        data["pairs"].append(dict(data["pairs"][0],source="base",target="shoe"))
        with self.assertRaisesRegex(ValueError,"one direction"):
            solve(**data)
