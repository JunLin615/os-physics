from copy import deepcopy
import unittest

import numpy as np

from os_physics import project
from test_partition_contact import case
from test_partition_memory import memory


def relax():
    job = case()
    memory(dict(fields=job["fields"],fill=job["edits"][0]["fill"]))
    step = job["edits"][1]
    law = step["advance"]["follower"]
    law.pop("translations_m")
    law["relaxation_laws"] = dict(A=dict(fraction=.75,tau_s=.5))
    for m in step["advance"]["material"].values():
        m.update(rho_kg_m3=1200,alpha_per_K=0)
    for k in ("xx","yy","zz","xy","yz","zx"):
        job["fields"]["bar"]["A"]["memory"]["internal"]["viscous_"+k] = [0.]
        step["fill"]["bar"]["A"]["memory"]["internal"]["viscous_"+k] = 0.
    job["edits"].append(dict(deepcopy(step),time_s=2))
    return job


class Relax(unittest.TestCase):
    def test_hold(self):
        history = project.run(relax(),"partition_history")["history"]
        steps = [s for h in history[1:] for s in h["interval"]["contact_steps"]]
        for n,s in enumerate(steps,1):
            r = s["constitutive"][0]
            np.testing.assert_allclose(r["stress_Pa"],
                np.array([-1200,-400,-400,0,0,0])*(.25+.75*.5**n),atol=1e-10)
            self.assertAlmostEqual(r["before_J"]+r["strain_work_J"],
                r["elastic_J"]+r["dissipated_J"]+r["backward_euler_J"],13)
            self.assertAlmostEqual(r["dissipated_J"],.75*.12/12*.25**n,13)
            self.assertAlmostEqual(r["strain_work_J"],0.,13)
        z = history[-1]["fields"]["bar"]["A"]["memory"]["internal"]
        self.assertAlmostEqual(z["viscous_xx"][0],-1e-4*15/16,14)
        self.assertAlmostEqual(z["age_s"][0],6)
        self.assertAlmostEqual(history[-1]["interval"]["materials"]["bar"]["A"]["imbalance_J"],0)
        total = sum(r["constitutive"][0]["dissipated_J"] for r in steps)
        self.assertAlmostEqual(sum(h["intervening_J"] for h in history),total,9)

    def test_free_axis(self):
        job = relax()
        from os_physics import partition_contact
        for group in job["fields"].values():
            for v in group.values():
                v["memory"]["velocity_m_s"] = [[0,0,0]]*4
        for step in job["edits"][1:]:
            a = step["advance"]
            a["fixed"].remove(3)
            f = a["follower"]
            f["expected"] = partition_contact.registration(step["rebuilt"],fixed=a["fixed"],skins=f["skins"])
        first = project.run(job,"partition_history")["history"][1]["interval"]["contact_steps"][0]
        # Both bar tetrahedra have dN1/dx=1, equal volume and zero shear on this mode.
        V = 1/12
        M = 1200*2*V/10
        expected = V*1200*(1+.625)/(M/.5**2+V*12e6*(1+.625))
        self.assertAlmostEqual(first["structure"]["displacement_m"][1][0],expected,12)
        for row in first["constitutive"]:
            self.assertAlmostEqual(row["before_J"]+row["strain_work_J"],
                row["elastic_J"]+row["dissipated_J"]+row["backward_euler_J"],13)
