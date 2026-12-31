import unittest
from tempfile import TemporaryDirectory

import numpy as np

from os_physics import follower_solid, follower_wear, segment_store
from test_follower_wear import job


class Chips(unittest.TestCase):
    def test_competition(self):
        j = job()
        args = {key:j[key] for key in ("geometry","bodies","pairs")}
        args["steps"] = j["batches"][0]
        for step in args["steps"]:
            step["loads"]["right"] = dict(translation_m=[-.02,0,-4e-6])
        # The nearer open partner masks the penetrated seat with the old policy.
        self.assertEqual(follower_solid.solve(**args)["history"][0]["contact"]["closed_m2"],0.)
        for pair in args["pairs"]:
            pair["competition"] = "minimum_gap"
        result = follower_solid.solve(**args)["history"][-1]["contact"]
        self.assertAlmostEqual(result["closed_m2"],1e-4)
        self.assertAlmostEqual(result["slip_work_J"],24e-6)
        self.assertEqual({s["target"] for s in result["samples"]},{"left"})
        args["pairs"][1].pop("competition")
        with self.assertRaisesRegex(ValueError,"competing"):
            follower_solid.solve(**args)

    def test_target(self):
        j = job()
        j["coupons"]["pad"]["rail"]["target_removed_m3"] = 1e-6
        j.update(retain_uncut=True,directions=dict(shoe="local",left="local"))
        result = follower_wear.solve(**j)
        batch = result["history"][0]
        ledger = batch["ledger"]
        self.assertAlmostEqual(ledger["slip_J"],24e-6,places=13)
        self.assertAlmostEqual(ledger["chip_m3"],36e-12,places=17)
        self.assertGreater(ledger["chip_J"],0.)
        self.assertAlmostEqual(ledger["chip_error_J"],0.,places=12)
        a,b = batch["cuts"]["left"],batch["cuts"]["shoe"]
        np.testing.assert_allclose(a["depth_m"][4:],1.2e-7,rtol=.004)
        np.testing.assert_allclose(b["depth_m"][:4],2.4e-7)
        self.assertAlmostEqual(sum(s["wear_m3"] for s in batch["target_sites"]["left"]),12e-12,places=21)
        self.assertAlmostEqual(batch["mapping"]["traction"]["shoe"]["spring_after_J"],0.)
        with TemporaryDirectory() as root:
            db = root+"/run.db"
            segment_store.create(db,j,analysis="follower_wear",source="synthetic",revision="d")
            a = segment_store.advance(db,revision="d",budget=1)
            segment_store.advance(db,revision="d",checkpoint=a["checkpoint"])
            self.assertEqual(segment_store.sample(db,1)["result"]["job"],result["job"])

    def test_uncut_partner(self):
        j = job()
        for step in j["batches"][0]:
            step["loads"]["shoe"]["translation_m"][0] += .005
            step["loads"]["right"] = dict(translation_m=[-.01,0,0])
        j["batches"] = j["batches"][:1]
        j["coupons"]["pad"]["rail"].update(target_removed_m3=1e-6,removed_m3=0.)
        j["coupons"]["pad"]["insert"].update(removed_m3=0.)
        j["retain_uncut"] = True
        r = follower_wear.solve(**j)["history"][0]
        data = r["mapping"]["traction"]["shoe"]
        self.assertAlmostEqual(data["after"]["partners"]["right"]["force_N"][0],-3.)
        self.assertAlmostEqual(data["after"]["partners"]["left"]["force_N"][0],0.)
        self.assertAlmostEqual(data["spring_after_J"],9e-6,places=13)

    def test_bent_facets(self):
        from os_physics import gmsh
        j = job()
        spec = j["geometry"]["bodies"]["shoe"]["mesh"]
        x = np.array(gmsh.read(**spec)["nodes_m"])
        x[1,2] += .001
        follower_wear._replace_nodes(spec,x)
        volume = [1e-12]*4+[0]*4
        follower_wear._cut(spec,["z-"],{},"local",volume)
        motion = np.array(gmsh.read(**spec)["nodes_m"])-x
        # The two single-face corners follow their own inward facet normals.
        np.testing.assert_allclose(motion[2],[0,0,6e-8],atol=1e-16)
        np.testing.assert_allclose(motion[1]/motion[1,2],[-.1,.1,1],atol=1e-10)

    def test_rim_cut(self):
        from os_physics import gmsh
        j = job()
        spec = j["geometry"]["bodies"]["shoe"]["mesh"]
        data = gmsh.read(**spec)
        x = np.array(data["nodes_m"])
        x[1,2] += .001
        # Taper one wall, which makes projected areas depth-dependent.
        x[[5,7],0] -= .002
        follower_wear._replace_nodes(spec,x)
        with self.assertRaisesRegex(ValueError,"wall junction"):
            follower_wear._cut(spec,["z-"],{},"walls",[1e-9]*4+[0]*4)
        x[1,0] -= .0002
        follower_wear._replace_nodes(spec,x)
        volume = [1e-9,2e-9,1e-9,3e-9]+[0]*4
        cut = follower_wear._cut(spec,["z-"],{},"walls",volume)
        y = np.array(gmsh.read(**spec)["nodes_m"])
        def size(nodes):
            tet = nodes[np.asarray(data["tetrahedra"])]
            return np.abs(np.linalg.det(tet[:,1:]-tet[:,:1])).sum()/6
        self.assertGreater(cut["sweep_iterations"],1)
        self.assertAlmostEqual(size(x)-size(y),sum(volume),19)
        np.testing.assert_allclose(y[:,1],x[:,1],atol=1e-17)
        # The bent front corner and rear corner follow their own side edges.
        for i in (1,3):
            np.testing.assert_allclose(np.cross(y[i]-x[i],x[i+4]-x[i]),0.,atol=1e-18)

    def test_both_walls(self):
        from os_physics import gmsh
        j = job()
        j["batches"] = j["batches"][:1]
        j["directions"] = dict(shoe="walls",left="walls")
        j["coupons"]["pad"]["rail"]["target_removed_m3"] = 1e-6
        for name,node in (("shoe",1),("left",5)):
            spec = j["geometry"]["bodies"][name]["mesh"]
            x = np.array(gmsh.read(**spec)["nodes_m"])
            x[node,2] += 8e-7
            follower_wear._replace_nodes(spec,x)
        batch = follower_wear.solve(**j)["history"][0]
        for name in ("shoe","left"):
            row = batch["cuts"][name]
            self.assertLess(abs(row["removed_m3"]/row["requested_m3"]-1),1e-6)
            self.assertAlmostEqual(row["swept_m3"],row["requested_m3"],21)
        self.assertAlmostEqual(batch["ledger"]["chip_error_J"],0.,12)
