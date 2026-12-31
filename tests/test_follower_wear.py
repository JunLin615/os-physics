import json
import unittest

import numpy as np

from os_physics import follower_wear, follower_solid
from test_follower_remesh import example


def job():
    j, steps, _ = example()
    return dict(**j, materials=dict(shoe="pad",left="rail",right="insert"), reference_K=300.,
                coupons=dict(pad=dict(
                    rail=dict(source="synthetic coupon A",slip_J=2.,removed_m3=2e-6),
                    insert=dict(source="synthetic coupon B",slip_J=2.,removed_m3=1e-6))),
                batches=[steps[:2],[steps[1]]])


class Wear(unittest.TestCase):
    def test_research(self):
        r = follower_wear.solve(**job())
        json.dumps(r,allow_nan=False)
        first,last = r["history"]
        self.assertAlmostEqual(first["ledger"]["slip_J"],24e-6,places=13)
        self.assertAlmostEqual(first["ledger"]["heat_error_J"],0.,places=14)
        cut = first["cuts"]["shoe"]
        self.assertAlmostEqual(cut["removed_m3"],24e-12,places=18)
        np.testing.assert_allclose(cut["depth_m"][:4],2.4e-7,rtol=1e-9)
        self.assertAlmostEqual(first["mapping"]["traction"]["shoe"]["combined"]["after"]["force_N"][2],27.6)
        self.assertAlmostEqual(last["run"]["history"][0]["contact"]["bodies"]["shoe"]["force_N"][2],27.6)
        self.assertEqual(last["cuts"],{})
        self.assertAlmostEqual(last["ledger"]["cumulative_slip_J"],24e-6,places=13)

    def test_two_partners(self):
        j = job()
        a,b = j["batches"][0]
        for s in (a,b):
            s["loads"]["shoe"]["translation_m"][0] += .005
            s["loads"]["right"] = dict(translation_m=[-.01,0,0])
        j["batches"] = [[a,b]]
        r = follower_wear.solve(**j)["history"][0]
        self.assertAlmostEqual(r["cuts"]["shoe"]["removed_m3"],18e-12,places=18)
        for k in ("left","right"):
            rows = [v for v in r["sites"]["shoe"] if v["target"]==k]
            self.assertAlmostEqual(sum(v["slip_J"] for v in rows),12e-6,places=13)
            self.assertAlmostEqual(r["ledger"]["friction_J"][k],8.4e-6,places=13)

    def test_prior(self):
        j = job()
        base = {k:j[k] for k in ("geometry","bodies","pairs")}
        j["restart"] = follower_solid.solve(**base,steps=j["batches"].pop(0),track_motion=True)["restart"]
        r = follower_wear.solve(**j)
        self.assertAlmostEqual(r["unlocated_prior_slip_J"],24e-6,places=13)
        self.assertEqual(r["history"][0]["cuts"],{})
        w = r["history"][0]["ledger"]["slip_J"]
        self.assertAlmostEqual(sum(r["pending_m3"].get("shoe",[])),w*1e-6,places=37)
        j["coupons"]["pad"]["rail"]["source"] = ""
        with self.assertRaisesRegex(ValueError,"provenance"):
            follower_wear.solve(**j)

    @unittest.expectedFailure  # #2694 original relative volume criterion
    def test_stationary_volume(self):
        j = job()
        base = {k:j[k] for k in ("geometry","bodies","pairs")}
        j["restart"] = follower_solid.solve(**base,steps=j["batches"].pop(0),track_motion=True)["restart"]
        r = follower_wear.solve(**j)["history"][0]
        requested = r["ledger"]["slip_J"]*1e-6
        removed = r["cuts"].get("shoe",{}).get("removed_m3",0.)
        self.assertLessEqual(abs(removed-requested),1e-6*requested)

    def test_partner_history(self):
        j = job()
        a,b = j["batches"][0]
        c,d = [dict(dt_s=1.,loads=dict(shoe=dict(translation_m=[x,0,-3e-6])))
               for x in (.02,.02001)]
        j["batches"] = [[a,b,c,d]]
        batch = follower_wear.solve(**j)["history"][0]
        self.assertEqual(len(batch["sites"]["shoe"]),12)
        self.assertAlmostEqual(batch["cuts"]["shoe"]["removed_m3"],36e-12,places=18)
        self.assertAlmostEqual(batch["ledger"]["slip_J"],48e-6,places=13)
        self.assertEqual(batch["run"]["restart"]["temperature_K"][:8],
                         batch["mapping"]["job"]["restart"]["temperature_K"][:8])

    @unittest.expectedFailure  # #2696 second intersection, keep the original criterion
    def test_two_cuts(self):
        j = job()
        a,b = j["batches"][0]
        c = dict(dt_s=1.,loads=dict(shoe=dict(translation_m=[2e-5,0,-3e-6])))
        j["batches"] = [[a,b],[c]]
        first,last = follower_wear.solve(**j)["history"]
        self.assertAlmostEqual(first["cuts"]["shoe"]["removed_m3"],24e-12,places=18)
        self.assertAlmostEqual(last["cuts"]["shoe"]["removed_m3"],27.6*.2*(10e-6-5.52e-6)*1e-6,places=18)
