import unittest
import numpy as np
from scipy.spatial.transform import Rotation
from scipy.integrate import quad
from test_partition_contact import case
from os_physics import partition_response,project


def shoe(level=1,dx=.0001):
    job = case()
    mesh = job["reference"]
    mesh["nodes_m"][6][0] = mesh["nodes_m"][7][1] = 1.1
    a = job["edits"][1]["advance"]
    from os_physics.partition_contact import registration
    f = a["follower"]
    f["expected"] = registration(mesh,fixed=a["fixed"],skins=f["skins"])
    f["pairs"][0]["competition"] = "minimum_gap"
    f["pairs"][0]["friction"]["wear_m3_J"] = .001
    rot = dict(bar=Rotation.from_rotvec([.0012,0.,0.]).as_matrix().tolist())
    f.update(split=True,front=True,front_levels=level,rotations=[rot,rot])
    f["translations_m"][1]["bar"][0] = dx
    return job


def exact(dx):
    height = .001/np.sin(.0012)
    edge = max(0.,height*(1-dx/.0002))
    def pressure(y):
        return 100*(1-y/height)
    def integral(q,start):
        return quad(lambda y:(1-y)*q(pressure(y)),start,height)[0]
    force = integral(lambda p:p,0.)
    work = integral(lambda p:.2*p*(dx-.2*p/1e5),edge)
    return force,work,integral(lambda p:.2*p,edge)


class Integrals(unittest.TestCase):
    def test_strip(self):
        force,work,_ = exact(.0001)
        errors = []
        for k in (0,1,2,3):
            r = project.run(shoe(k),"partition_history")["history"][1]["interval"]
            last = r["contact_steps"][-1]
            c = last["contact"]
            v = c["front"]["integrals"]
            errors.append(abs(v["slip_J"]-work))
            self.assertAlmostEqual(v["normal_N"],force,11)
            self.assertAlmostEqual(c["bodies"]["bar"]["force_N"][2],force,11)
            self.assertAlmostEqual(v["wear_m3"],.001*v["slip_J"],15)
            self.assertAlmostEqual(v["sticking_m2"]+v["sliding_m2"],c["front"]["closed_m2"],12)
            self.assertAlmostEqual(r["imbalance_J"],0.,10)
            # Independent strip integral of linear temperatures on the
            # first thermal traces of the bar and the seat.
            def face(ids):
                return [last["temperature_K"][last["trace_nodes"].index(i)] for i in ids]
            a,b,d = face([0,1,2])
            e,f,g = face([5,6,7])
            def flux(y):
                x = (1-y)/2
                left = a+(b-a)*x+(d-a)*y
                right = e+(f-e)*(x+.0001)/1.1+(g-e)*y*np.cos(.0012)/1.1
                return (right-left)*2*(1-y)
            observed = quad(flux,0,.001/np.sin(.0012))[0]
            self.assertAlmostEqual(v["conduction_to_source_W"],observed,10)
        self.assertLess(errors[-1],work*.003)
        self.assertLess(errors[-1],errors[0]/100)

    def test_paths(self):
        h = 1e-7
        r = partition_response.solve(nominal=shoe(1),plus=shoe(1,.0001+h),
            minus=shoe(1,.0001-h),step=h,method="paths")["steps"][-1]
        values = r["central"]["front_integrals"]
        self.assertAlmostEqual(values["slip_J"],r["central"]["slip_J"],10)
        self.assertAlmostEqual(values["wear_m3"],.001*values["slip_J"],10)
        self.assertAlmostEqual(values["slip_J"],exact(.0001)[2],delta=.01)
        with self.assertRaisesRegex(ValueError,"front_levels"):
            project.run(shoe(-1),"partition_history")
