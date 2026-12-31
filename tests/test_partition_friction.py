import unittest

import numpy as np

from os_physics import project, _partition_friction
from test_partition_spin import spin
from test_partition_clock import schedule


def job():
    j = spin()
    f = schedule(j)
    f.update(start_m=dict(bar=[0,0,-.011]),
             translations_m=[dict(bar=[0,0,-.0109]),dict(bar=[0,0,-.0108])],
             supports=dict(all=j["edits"][1]["advance"]["fixed"]),
             friction_tables=dict(bar=dict(seat=[[295,.2,.1],[310,.05,.85]])))
    j["edits"] = j["edits"][:2]
    return j


class Feedback(unittest.TestCase):
    def test_spin(self):
        interval = project.run(job(),"partition_history")["history"][1]["interval"]
        work = 0
        temperatures = []
        for step in interval["contact_steps"]:
            contact = step["contact"]
            source = 0
            for sample in contact["samples"]:
                if "slip_work_J" not in sample:
                    continue
                t = sample["interface_K"]
                temperatures.append(t)
                mu = .2-.01*(t-295)
                self.assertAlmostEqual(sample["mu"],mu)
                q = sample["slip_m"]*sample["area_m2"]*sample["pressure_Pa"]*mu
                source += q*(.1+.05*(t-295))
                work += q
            self.assertAlmostEqual(source,contact["bodies"]["bar"]["friction_J"],12)
            self.assertAlmostEqual(source,contact["pairs"]["bar"]["seat"]["source_J"],12)
            self.assertLess(step["residual_W"],1e-9)
        self.assertGreater(np.ptp(temperatures),.01)
        self.assertGreater(work,0.)
        self.assertAlmostEqual(work,interval["contact_J"],11)
        self.assertAlmostEqual(interval["imbalance_J"],0.,9)

    def test_tangent(self):
        skins = {k:dict(rows=[np.arange(i,i+3)]) for k,i in (("a",0),("b",3))}
        search = dict(a=dict(b=dict(friction=dict(kt_Pa_m=1e5,mu=.2))))
        _partition_friction.install(search,dict(a=dict(b=[[295,.2,.1],[310,.05,.85]])))
        w,v = np.array([.1,.4,.5]),np.array([.3,.5,.2])
        sample = dict(source="a",target="b",face=0,target_face=0,quadrature=0,
                      source_shape=w,target_shape=v,pressure_Pa=100,area_m2=.5,sliding=True)
        def powers(t):
            temp = .5*(w@t[:3]+v@t[3:])
            mu,share = .2-.01*(temp-295),.1+.05*(temp-295)
            return np.r_[w*share,v*(1-share)]*50*mu*(.005-.001*mu)/.4
        t = np.arange(300.,306.)
        for s in skins.values():
            s["t"] = t
        law = _partition_friction.local(sample,skins,search["a"]["b"]["friction"])
        sample.update(slip_m=.005-.001*law["mu"],slip_work_J=powers(t).sum()*.4)
        actual = _partition_friction.tangent([sample],skins,search,.4,6)
        h = np.eye(6)*1e-3
        expected = np.array([(powers(t+d)-powers(t-d))/.002 for d in h]).T
        np.testing.assert_allclose(actual.toarray(),expected,atol=1e-12)

    def test_domain(self):
        j = job()
        j["edits"][1]["advance"]["follower"]["friction_tables"]["bar"]["seat"][1][0] = 296
        with self.assertRaisesRegex(ValueError,"outside table"):
            project.run(j,"partition_history")
