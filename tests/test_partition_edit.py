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
