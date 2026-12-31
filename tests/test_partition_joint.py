import unittest

import numpy as np
from scipy.sparse import csr_matrix

from os_physics import partition_contact, project
from test_partition_contact import case
from test_partition_relax import relax
from test_partition_spin import turn


def joint_job(load=0.,report=True):
    j = relax()
    j["edits"] = j["edits"][:2]
    a = j["edits"][1]["advance"]
    for m in a["material"].values():
        m["alpha_per_K"] = 1e-5
    for group in j["fields"].values():
        for v in group.values():
            v["memory"]["velocity_m_s"] = [[0]*3]*4
    a["fixed"] = sorted(set(range(27))-{0,2,15,17})
    forces = np.zeros((9,3))
    forces[0,2] = 3+2*load
    changes = [dict(time_s=.5,loads_N=forces.tolist(),cell_power_W=[1+load,0,0])]
    f = a["follower"]
    f.update(start_rotations={},rotations=[dict(bar=turn(x)) for x in (.01,.02)],
             translations_m=[dict(bar=[x,0,-.011]) for x in (0.,.005)],
             load_changes=changes,friction_tables=dict(bar=dict(seat=[[295,.2,.1],[310,.05,.85]])),
             joint=dict(step_m=1e-7,step_K=1e-3,report=report))
    f["expected"] = partition_contact.registration(j["reference"],fixed=a["fixed"],
        skins=f["skins"],load_changes=changes)
    return j


def last(j):
    return project.run(j,"partition_history")["history"][1]["interval"]["contact_steps"][-1]


class Joint(unittest.TestCase):
    def test_reaction(self):
        row = last(joint_job())
        jac = row["jacobian"]
        J = csr_matrix((jac["data"],jac["indices"],jac["indptr"]),shape=jac["shape"]).toarray()
        self.assertEqual(jac["mechanical_dofs"],27)
        self.assertGreater(row["contact"]["slip_work_J"],0.)
        fixed = row["registration"]["fixed"]
        active = sorted(set(range(len(J)))-set(fixed))
        delta = np.zeros(len(J))
        rhs = np.zeros(len(J))
        rhs[2] = 2.
        rhs[27:31] = .25
        delta[active] = np.linalg.solve(J[np.ix_(active,active)],rhs[active])
        reaction = J @ delta-rhs

        increment = partition_contact.linear_response(row,loads_N=rhs[:27].reshape(-1,3),trace_W=rhs[27:])
        np.testing.assert_allclose(increment["temperature_K"],delta[27:],atol=1e-13)
        np.testing.assert_allclose(np.ravel(increment["reaction_N"])[fixed],reaction[fixed],atol=1e-12)
        self.assertLess(increment["residual_W"],1e-13)
        self.assertLess(increment["residual_N"],1e-12)

        def response(load):
            # The finite pair uses the original staggered correction path.
            j = joint_job(load,False)
            j["edits"][1]["advance"]["follower"].pop("joint")
            s = last(j)
            r = s["structure"]
            return np.r_[np.ravel(r["displacement_m"]),s["temperature_K"],
                         np.ravel(r["reaction_N"])[fixed]]
        h = .001
        observed = (response(h)-response(-h))/(2*h)
        np.testing.assert_allclose(delta[:27],observed[:27],rtol=2e-6,atol=1e-12)
        np.testing.assert_allclose(delta[27:],observed[27:39],rtol=2e-6,atol=1e-9)
        np.testing.assert_allclose(reaction[fixed],observed[39:],rtol=2e-6,atol=1e-8)
        self.assertAlmostEqual(row["structure"]["work"]["imbalance_J"],0.,10)

    def test_release(self):
        j = case()
        a = j["edits"][1]["advance"]
        a["substeps"] = 4
        f = a["follower"]
        f.update(joint=dict(step_m=1e-7,step_K=.001),release_heat=True,carry=True)
        f["translations_m"] += [dict(bar=[.01,0,0])]*2
        interval = project.run(j,"partition_history")["history"][1]["interval"]
        s = interval["contact_steps"]
        third = s[2]["contact"]
        self.assertFalse(s[2]["state"]["anchors"])
        self.assertAlmostEqual(third["released_J"],.5*.5*1e5*.0002**2,13)
        self.assertAlmostEqual(sum(r["source_J"] for r in third["openings"]),.0003,13)
        self.assertAlmostEqual(third["bodies"]["seat"]["heat_W"],.0007/.25,13)
        self.assertEqual(s[3]["contact"]["released_J"],0.)
        self.assertAlmostEqual(interval["contact_J"],.049,12)
        self.assertAlmostEqual(interval["imbalance_J"],0.,10)

    def test_release_derivative(self):
        j = case()
        a = j["edits"][1]["advance"]
        a["substeps"] = 3
        f = a["follower"]
        f.update(joint=dict(step_m=1e-7,step_K=.001,report=True),release_heat=True,
                 friction_tables=dict(bar=dict(seat=[[295,.2,.1],[310,.2,.85]])))
        f["translations_m"].append(dict(bar=[.01,0,0]))
        row = last(j)
        jac = row["jacobian"]
        J = csr_matrix((jac["data"],jac["indices"],jac["indptr"]),shape=jac["shape"])
        # Uniform temperature shift cancels conduction. Material A stores
        # 2 J/K and receives an extra .05/K of the released 1 mJ.
        self.assertAlmostEqual(J[27:31,27:].sum(),3*(2.-.05*.001),11)
        self.assertAlmostEqual(J[27:,27:].sum(),3*(2.+4.+72*.99/6),10)

    def test_mass(self):
        j = joint_job()
        a = j["edits"][1]["advance"]
        a["fixed"] = list(range(27))
        f = a["follower"]
        f.pop("load_changes")
        f.pop("friction_tables")
        f.pop("translations_m")
        f.pop("relaxation_laws")
        for material in a["material"].values():
            material["alpha_per_K"] = 0.
        f["expected"] = partition_contact.registration(j["reference"],fixed=a["fixed"],skins=f["skins"])
        row = last(j)
        base = np.zeros((9,3))
        base[:5,0] = 1e-5
        result = partition_contact.linear_response(row,prescribed_m=base)
        # Rigid translation produces no elastic strain. Two 100 kg cells
        # accelerate through delta x / dt², and the reaction is in local axes.
        np.testing.assert_allclose(np.sum(result["reaction_N"],axis=0),[.008,0,0],atol=1e-12)

    def test_branch(self):
        j = case()
        f = j["edits"][1]["advance"]["follower"]
        f["joint"] = dict(step_m=.005,step_K=.001)
        with self.assertRaisesRegex(ValueError,"changed contact branch"):
            last(j)
