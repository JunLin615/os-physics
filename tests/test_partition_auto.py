"""Independent volume checks and seam transport in material coordinates."""
from copy import deepcopy
import unittest

import numpy as np

from os_physics import project
from os_physics._partition_radial import kernel, overlap, resolve
from os_physics.partition_surfaces import _exterior
from test_partition_radial import radial


def wall():
    from os_physics import mesh,parts
    spec = dict(shape=[3,3,1],size_m=[6,6,2],origin_m=[-3,-3,0])
    grid = mesh.solve(frame="bench",**spec)
    spec["holes"] = [[[1/3,1/3],[2/3,2/3]]]
    parts._perforate(grid,spec["holes"])
    faces = [t for side in ("x+","y+","x-","y-")
             for t in parts._wall(grid,spec,0,side).tolist()]
    return dict(frame="bench",nodes_m=grid["nodes_m"],tetrahedra=grid["tetrahedra"],
                faces=dict(top=faces),cell_regions=["A"]*48,cell_bodies=["bar"]*48)


def job(old=None,new=None):
    if old is None:
        old = wall()
        new = deepcopy(old)
        new["faces"]["top"].reverse()
    n = len(old["nodes_m"])
    fields = dict(nodes=list(range(n)),temperature_K=[303]*n,displacement_m=[[0]*3]*n)
    edit = dict(rebuilt=new,time_s=0,fill={"bar":{"A":dict(temperature_K=300,displacement_m=[0]*3)}},
                radial_origins_m={"top":{"partition":"auto"}})
    return dict(reference=old,edits=[edit],gauges={"top":["bar","A"]},fields={"bar":{"A":fields}},
                reference_K=300,capacity_J_m3K={"A":24})


def square(order):
    nodes = [[0,0,1],[1,0,1],[1,1,1],[0,1,1],[.5,.5,0]]
    return dict(frame='bench',nodes_m=nodes,tetrahedra=[t[::-1]+[4] for t in order],faces=dict(top=order),
                cell_regions=["A"]*2,cell_bodies=["bar"]*2)


def skin(mesh):
    exterior = _exterior(mesh)
    faces = [exterior[tuple(sorted(t))] for t in mesh["faces"]["top"]]
    return dict(tri=np.stack([f[2] for f in faces]),n=np.stack([f[3] for f in faces]),
                material=["A"]*len(faces))


class Auto(unittest.TestCase):
    def test_bore(self):
        case = job()
        old,new = case["reference"],case["edits"][0]["rebuilt"]
        a,b = skin(old),skin(new)
        with self.assertRaisesRegex(ValueError,"no resolved"):
            kernel(a["tri"],a["n"])
        gauge = project.run(case,"partition_history")["history"][0]["gauges"]["top"]
        atlas = gauge["radial_atlas"]
        self.assertAlmostEqual(gauge["area_m2"],16.)
        self.assertAlmostEqual(gauge["mean_K"],303.)
        self.assertGreater(len(atlas["centers_m"]),1)
        self.assertLessEqual(len(atlas["centers_m"]),4)
        self.assertEqual(atlas["before"],atlas["after"][::-1])
        for table in overlap(a,b,atlas,[(1.,None)]):
            np.testing.assert_allclose([sum(row.values()) for row in table],[2/3]*24)

    def test_diagonals(self):
        old = square([[0,1,2],[0,2,3]])
        new = square([[0,1,3],[1,2,3]])
        request = dict(before=["a","b"],after=["a","b"],
                       centers_m=dict(a=[0,0,0],b=[1,1,0]))
        for routes,expected in (([],.5),([["a","b"]],.75),([["a","b"],["b","a"]],1.)):
            request["exchange"] = routes
            atlas = resolve(old,new,"top",request,None)
            case = job(old,new)
            case["edits"][0]["radial_origins_m"]["top"] = request
            gauge = project.run(case,"partition_history")["history"][0]["gauges"]["top"]
            self.assertAlmostEqual(gauge["area_m2"],expected)
            for table in overlap(skin(old),skin(new),atlas,[(1.,None)]):
                self.assertAlmostEqual(sum(sum(row.values()) for row in table),expected)
        new["nodes_m"] = (np.array(new["nodes_m"])*.9).tolist()
        request["centers_m"]["b"] = [1,0,0]
        with self.assertRaisesRegex(ValueError,"overlapping radial exchange"):
            resolve(old,new,"top",request,None)

    def test_cut(self):
        from scipy.spatial import ConvexHull
        job = radial()
        for edit in job["edits"][1:]:
            edit["radial_origins_m"]["top"] = dict(partition="auto")
        rows = project.run(job,"partition_history")["history"]
        cut = rows[1]
        def volume(mesh):
            nodes = np.unique(mesh["faces"]["top"])
            return ConvexHull(np.asarray(mesh["nodes_m"])[nodes]).volume
        loss = volume(job["reference"])-volume(cut["retreat"]["rebuilt"])
        self.assertAlmostEqual(loss,48e-6,12)
        self.assertAlmostEqual(cut["gauges"]["top"]["materials"]["A"]["swept_m3"],loss,12)
        transfer = rows[2]["interval"]["contact_steps"][0]["skin_transfer"]["bar"]
        self.assertAlmostEqual(transfer["wear"]["retained"]["slip_J"],.048)
