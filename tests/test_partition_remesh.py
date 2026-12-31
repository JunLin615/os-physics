"""Topology-independent gauge exchange on remeshed parts."""
import unittest
import numpy as np

from os_physics import project
from os_physics._partition_radial import resolve,overlap
from test_partition_auto import job,skin,square,wall


def bore():
    a,b = wall(),wall()
    # Reversing both z and x preserves cell orientation and changes
    # triangulation on two sides. Use a larger hole and shorter bar.
    b["nodes_m"] = (np.asarray(b["nodes_m"])*[-1.2,1.2,-.8]+[0,0,1.8]).tolist()
    b["faces"]["top"].reverse()
    case = job(a,b)
    centers = {}
    tags = []
    for n in skin(a)["n"]:
        key = str(int(n @ [1,2,3]))
        tags.append(key)
        centers[key] = ([0,0,1]-2*n).tolist()
    case["edits"][0]["radial_origins_m"]["top"] = dict(
        partition="remesh",max_travel_m=.4,before=tags,centers_m=centers)
    return case


def run(case):
    return project.run(case,"partition_history")["history"][0]["gauges"]["top"]


class Remesh(unittest.TestCase):
    def test_bore(self):
        gauge = run(bore())
        # Four disjoint square frusta inside the nonconvex bar.
        # Independently integrate cross sections normal to each wall.
        from scipy.integrate import quad
        loss = 4*quad(lambda x: (2-2*x)**2,0,.2)[0]
        self.assertAlmostEqual(gauge["materials"]["A"]["swept_m3"],loss,12)
        self.assertAlmostEqual(gauge["area_m2"],16*.8**2)
        self.assertAlmostEqual(gauge["materials"]["A"]["lost_m2"],0.)
        self.assertEqual(len(gauge["radial_atlas"]["exchange"]),8)

    def test_connectivity(self):
        a = square([[0,1,2],[0,2,3]])
        b = square([[0,1,3],[1,2,3]])
        case = job(a,b)
        request = {"partition":"remesh","max_travel_m":.05}
        case["edits"][0]["radial_origins_m"]["top"] = request
        self.assertAlmostEqual(run(case)["area_m2"],1.)
        request.update(before=["a","b"],centers_m={"a":[0,0,0],"b":[1,1,0]})
        gauge = run(case)
        atlas = gauge["radial_atlas"]
        self.assertEqual(len(atlas["exchange"]),4)
        for table in overlap(skin(a),skin(b),atlas,[(1.,None)]):
            self.assertAlmostEqual(sum(sum(row.values()) for row in table),1.)
        b["faces"]["top"].pop()
        self.assertAlmostEqual(run(case)["materials"]["A"]["lost_m2"],.5)
        b["nodes_m"] = (np.array(b["nodes_m"])*.9).tolist()
        gauge = run(case)
        self.assertEqual(gauge["status"],"lost")
        self.assertEqual(gauge["radial_atlas"]["unmatched_after"],["receiver:0"])
        request["max_travel_m"] = .3
        request["centers_m"]["b"] = [1,0,0]
        with self.assertRaisesRegex(ValueError,"overlapping radial exchange"):
            resolve(a,b,"top",request,None)
