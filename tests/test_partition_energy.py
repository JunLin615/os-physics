import unittest

from os_physics import partition_edit, project
from test_partition_memory import memory
from test_partition_edit import job
from test_partition_relax import relax


class Energy(unittest.TestCase):
    def test_cut(self):
        j = job()
        memory(j)
        j["energy"] = dict(material={m:dict(E_Pa=1e7,nu=.25,rho_kg_m3=1200) for m in "AB"})
        r = partition_edit.solve(**j)["materials"]["bar"]
        # Uniform motion in B. Half removed with 6 K * 48 J/m³/K.
        b = r["B"]["energy"]
        self.assertAlmostEqual(b["chip_enthalpy_J"],12.)
        self.assertAlmostEqual(b["kinetic"]["removed_J"],.5*1200*.01**2/24)
        self.assertAlmostEqual(b["kinetic"]["projection_loss_J"],0.)
        self.assertAlmostEqual(b["equilibrium"]["removed_J"],.5*12e6*1e-8/24)
        # L2 projection of a step in velocity onto the enlarged A tetrahedron.
        # N0-N3 is orthogonal to N1, N2 and unity in the receiver.
        # Its mean over the donor is 1/6, mean square over receiver 1/10.
        second = (2/3)**2+(2/3/6)**2/(1/10)
        self.assertAlmostEqual(r["A"]["energy"]["kinetic"]["projection_loss_J"],
                               .5*1200*.01**2*(2/3-second)/8)
        # B affine v_x=z. Remaining simplex has vertices at z=.75,0,0,1.
        j["fields"]["bar"]["B"]["memory"]["velocity_m_s"] = [[z,0,0] for z in (0,0,.5,1)]
        j["energy"]["base_velocity_m_s"] = dict(bar=[.2,0,0])
        b = partition_edit.solve(**j)["materials"]["bar"]["B"]["energy"]
        v = [.2,.2,.95,1.2]
        self.assertAlmostEqual(b["kinetic"]["retained_J"],.5*1200*(sum(v)**2+sum(x*x for x in v))/20/24)

    def test_driven_maxwell(self):
        j = relax()
        step = j["edits"][1]
        a = step["advance"]
        f = a["follower"]
        step["energy"] = dict(material=a["material"],relaxation_laws=f["relaxation_laws"],
                              base_velocity_m_s=dict(bar=[.004,0,0]))
        f.update(start_m={},translations_m=[dict(bar=[.001,0,0]),dict(bar=[.003,0,0])])
        r = project.run(j,"partition_history")["history"][1]
        storage = r["materials"]["bar"]["A"]["energy"]
        self.assertAlmostEqual(storage["equilibrium"]["before_J"],.25*.005)
        self.assertAlmostEqual(storage["maxwell"]["before_J"],.75*.005/16)
        self.assertAlmostEqual(storage["kinetic"]["before_J"],.5*1200*.004**2/12)
        w = r["interval"]["structure"]["work"]
        self.assertAlmostEqual(w["constraint_J"],1200/6*(.004-.002)/.5*.002)
        self.assertAlmostEqual(w["backward_euler_J"],.5*1200/6*.002**2)
        self.assertAlmostEqual(w["imbalance_J"],0.,13)
