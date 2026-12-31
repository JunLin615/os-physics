import json
import subprocess
import sys
import unittest

import numpy as np

from os_physics import partition_edit


def mesh(h, name="B"):
    # Slice one unit simplex by moving a point on the z edge.
    return dict(frame="bench", faces={}, nodes_m=[[0,0,0],[1,0,0],[0,1,0],[0,0,h],[0,0,1]],
                tetrahedra=[[0,1,2,3],[3,1,2,4]], cell_bodies=["bar","bar"], cell_regions=["A",name])


def job():
    def point(z, material):
        return dict(body="bar",material=material,point_m=[0,0,z])

    return dict(reference=mesh(.5),rebuilt=mesh(.75),reference_K=300,
        fields=dict(bar=dict(
            A=dict(nodes=[0,1,2,3],temperature_K=[302]*4,displacement_m=[[.1,0,0]]*4),
            B=dict(nodes=[1,2,3,4],temperature_K=[306]*4,displacement_m=[[0,.2,0]]*4))),
        fill=dict(bar=dict(A=dict(temperature_K=303,displacement_m=[.1,0,0]),
                           B=dict(temperature_K=301,displacement_m=[0,0,0]))),
        capacity_J_m3K=dict(A=24,B=48,C=72),
        points=dict(a=point(.625,"A"),b=point(.625,"B"),c=point(.8,"B"),
                    d=point(.9,"A"),first=point(0,"A"),ab=point(.75,"B")))


class Partition(unittest.TestCase):
    def test_move(self):
        j = job()
        r = partition_edit.solve(**j)
        self.assertEqual(json.loads(subprocess.check_output(
            [sys.executable,"-m","os_physics.partition_edit","-"],input=json.dumps(j).encode())),r)
        for k,v in dict(before_J=28,retained_J=16,removed_J=12,added_J=3,after_J=19,
                        removed_m3=1/24,added_m3=1/24,imbalance_J=0).items():
            self.assertAlmostEqual(r["totals"][k],v)
        for k,v in dict(a="added",b="removed",c="retained",d="missing",first="retained").items():
            self.assertEqual(r["lineage"][k]["status"],v)
        self.assertIsNone(r["lineage"]["b"]["after"])
        self.assertEqual(r["lineage"]["ab"]["after"]["cell"],1)
        for name,shift in (("A",[.1,0,0]),("B",[0,.2,0])):
            np.testing.assert_allclose(r["fields"]["bar"][name]["displacement_m"],[shift]*4,atol=1e-14)
        self.assertAlmostEqual(r["fields"]["bar"]["B"]["temperature_K"][0],306)
        self.assertLess(max(r["fields"]["bar"]["A"]["temperature_K"]),304)
        follow = partition_edit.solve(**dict(j,reference=j["rebuilt"],fields=r["fields"]))
        self.assertAlmostEqual(follow["totals"]["before_J"],19)

    def test_replace(self):
        j = job()
        j["rebuilt"] = mesh(.5,"C")
        j["fill"]["bar"]["C"] = j["fill"]["bar"].pop("B")
        r = partition_edit.solve(**j)
        self.assertAlmostEqual(r["materials"]["bar"]["B"]["removed_J"],24)
        self.assertAlmostEqual(r["materials"]["bar"]["C"]["added_J"],6)
        self.assertEqual(r["lineage"]["c"]["status"],"removed")
        j["fields"]["bar"]["A"]["nodes"].reverse()
        with self.assertRaisesRegex(ValueError,"node IDs"):
            partition_edit.solve(**j)

    def test_solved_interval(self):
        from os_physics import examples, project
        case = examples.load("analysis/partition_history")
        r = project.run(case,"partition_history")
        self.assertEqual(r["lineage"]["b"]["generations"],2)
        fields = r["history"][0]["fields"]
        fields["bar"]["B"]["temperature_K"] = [312]*4
        case["edits"][1]["solved"] = dict(fields=fields,source="synthetic uniform 6 K rise in B")
        report = project.run(case,"partition_history")
        self.assertAlmostEqual(report["totals"]["intervening_J"],12.)
        self.assertAlmostEqual(report["totals"]["imbalance_J"],0.)
        self.assertAlmostEqual(report["totals"]["after_J"]-r["totals"]["after_J"],12.)
        case["edits"][1]["time_s"] = 1
        with self.assertRaisesRegex(ValueError,"ordered"):
            project.run(case,"partition_history")

    def test_internal_step(self):
        from os_physics import examples, project
        case = examples.load("analysis/partition_history")
        step = dict(source="synthetic",substeps=4,conductivity_W_mK=dict(A=1,B=3),
            interfaces=[dict(sides=[["bar","A"],["bar","B"]],W_m2K=2)],
            material={m:dict(E_Pa=1e8,nu=.25,alpha_per_K=1e-5) for m in "AB"},
            cell_power_W=[1,0],fixed=[0,1,2,4,5,8])
        case["edits"][1]["advance"] = step
        r = project.run(case,"partition_history")
        self.assertAlmostEqual(r["totals"]["intervening_J"],1.)
        interval = r["history"][1]["interval"]
        transfer = interval["interfaces"][0]["left_to_right_J"]
        self.assertLess(transfer,0)
        for key,energy in (("A",1-transfer),("B",transfer)):
            self.assertAlmostEqual(interval["materials"]["bar"][key]["stored_J"],energy)
        # Direct linear polynomial fit for the four shape gradients and
        # independent 3-midpoint surface integration, dense thermal solve.
        mesh = case["edits"][0]["rebuilt"]
        x = np.asarray(mesh["nodes_m"])
        y = np.concatenate([r["history"][0]["fields"]["bar"][k]["temperature_K"] for k in "AB"])
        K = np.zeros((8,8))
        for i,k in enumerate((1,3)):
            block = slice(4*i,4*i+4)
            A = np.column_stack([np.ones(4),x[i:i+4]])
            G = np.linalg.solve(A,np.eye(4))[1:]
            K[block,block] = k*abs(np.linalg.det(A))/6*(G.T@G)
        for w in .5*(1.-np.eye(3)):
            a = np.r_[0,w,-w,0]
            K += 2*np.sqrt(1+2*.75**2)/6*np.outer(a,a)
        C = np.diag([.75]*4+[.5]*4)
        for _ in range(4):
            y = np.linalg.solve(4*C+K,4*C@y+([.25]*4+[0]*4))
        np.testing.assert_allclose(y,np.concatenate([interval["fields"]["bar"][k]["temperature_K"]
                                                       for k in "AB"]),rtol=1e-13)
        # Equal free dilation, including on the common nodes.
        for entry in case["fields"]["bar"].values():
            entry["temperature_K"] = [310]*4
        for entry in case["edits"][0]["fill"]["bar"].values():
            entry["temperature_K"] = 310
        step["cell_power_W"] = [0,0]
        interval = project.run(case,"partition_history")["history"][1]["interval"]
        np.testing.assert_allclose(interval["structure"]["displacement_m"],1e-4*x,atol=1e-15)
        step["interfaces"] = []
        with self.assertRaisesRegex(ValueError,"every interface"):
            project.run(case,"partition_history")
