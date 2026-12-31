import unittest

import numpy as np

from os_physics import follower_contact, partition_contact, project
from test_partition_contact import case


def crossed():
    bodies = dict(pad=[[0,2,1]],left=[[0,1,2]],right=[[0,1,2]])
    step = dict(pad=dict(nodes_m=[[0,0,0],[1,0,0],[0,1,0]],temperature_K=[300,301,300]))
    pairs = []
    for name,m in zip(("left","right"),(-.01,.01)):
        step[name] = dict(nodes_m=[[x,y,.01+m*(x-.3)] for x,y in ((-1,-1),(4,-1),(-1,4))],
                          temperature_K=[300]*3)
        pairs.append(dict(source="pad",target=name,competition="minimum_gap",search_m=.1,
                          h_W_m2K=1.,kn_Pa_m=100.,slope_W_KN=2.))
    return dict(frame="bench",bodies=bodies,steps=[step],pairs=pairs,split=True)


class Envelope(unittest.TestCase):
    def test_crossing(self):
        out = follower_contact.solve(**crossed())["history"][0]
        # Winner switches at x=0.3. Integrate by vertical slices.
        x = np.polynomial.Polynomial([0.,1.])
        expected = 0.
        for name,m,a,b in (("left",-.01,0.,.3),("right",.01,.3,1.)):
            p = 100*(.01+m*(x-.3))/np.sqrt(1+m*m)
            f = ((1-x)*p).integ()
            h = ((1-x)*x*(1+2*p)).integ()
            nodal = ((1-x)*x*x*(1+2*p)).integ()
            expected -= nodal(b)-nodal(a)
            force = np.array([m,0,-1])*(f(b)-f(a))/np.sqrt(1+m*m)
            np.testing.assert_allclose(out["bodies"][name]["force_N"],force,atol=1e-13)
            self.assertAlmostEqual(out["bodies"][name]["heat_W"],h(b)-h(a),12)
        self.assertAlmostEqual(out["bodies"]["pad"]["nodal_power_W"][1],expected,12)
        np.testing.assert_allclose(out["residual"]["moment_Nm"],0,atol=1e-13)

    def test_footprint(self):
        j = crossed()
        j["pairs"].pop()
        j["steps"][0]["left"]["nodes_m"] = [[0,0,.01],[.1,0,.01],[0,.1,.01]]
        out = follower_contact.solve(**j)["history"][0]
        self.assertAlmostEqual(out["closed_m2"],.005)
        self.assertAlmostEqual(out["unmapped_m2"],.495)
        # Opening at x=.04, reach truncates at x=.01.
        j["pairs"][0]["search_m"] = .003
        j["steps"][0]["pad"]["nodes_m"] = [[0,0,.006],[1,0,.106],[0,1,.006]]
        out = follower_contact.solve(**j)["history"][0]
        self.assertAlmostEqual(out["closed_m2"],.5*(.09**2-.06**2)*np.sqrt(1.01))

    def test_coupled(self):
        job = case()
        advance = job["edits"][1]["advance"]
        f = advance["follower"]
        f.update(split=True)
        f["pairs"][0]["competition"] = "minimum_gap"
        result = project.run(job,"partition_history")["history"][1]["interval"]
        self.assertAlmostEqual(result["contact_J"],.5*.995**2*20*.0048)
        f["pairs"][0].pop("friction")
        advance["fixed"].remove(2)
        f["expected"] = partition_contact.registration(job["reference"],fixed=advance["fixed"],skins=f["skins"])
        out = project.run(job,"partition_history")["history"][1]["interval"]
        self.assertLess(abs(out["imbalance_J"]),1e-8)
        self.assertLess(out["contact_steps"][1]["residual_N"],1e-7)
        self.assertLess(out["contact_steps"][1]["contact"]["closed_m2"],.499)
