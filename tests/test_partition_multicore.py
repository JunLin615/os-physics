import unittest
import numpy as np

from os_physics import project
from os_physics._partition_radial import kernel,overlap
from os_physics.partition_surfaces import _exterior
from test_partition_radial import radial


def twin(split=False):
    job = radial(split)
    m = job["reference"]
    m["nodes_m"] += [[x+4,y,z] for x,y,z in m["nodes_m"]]
    for rows in [m["tetrahedra"],*m["faces"].values()]:
        rows += [[i+9 for i in t] for t in rows]
    for key in ["cell_regions","cell_bodies"]:
        m[key] *= 2
    for group in job["fields"].values():
        for data in group.values():
            data["nodes"] += [i+9 for i in data["nodes"]]
            data["temperature_K"] *= 2
            data["displacement_m"] *= 2
    for edit in job["edits"][1:]:
        edit["radial_origins_m"]["top"] = {}
        edit["advance"]["follower"]["pairs"][0]["competition"] = "minimum_gap"
    return job


class Multicore(unittest.TestCase):
    def test_twin(self):
        for split in (False,True):
            job = twin(split)
            if split:
                for i in (6,15):
                    job["reference"]["nodes_m"][i][0] += .1
                    job["reference"]["nodes_m"][i+1][1] += .1
            faces = [f for f in _exterior(job["reference"]).values() if f[1][0]=="bar"]
            with self.assertRaisesRegex(ValueError,"no resolved"):
                kernel([f[2] for f in faces],[f[3] for f in faces])
            rows = project.run(job,"partition_history")["history"]
            cut = rows[1]
            gauge = cut["gauges"]["top"]
            self.assertEqual(len(gauge["radial_atlas"]["centers_m"]),2)
            self.assertAlmostEqual(gauge["area_m2"],cut["surfaces"]["top"]["area_m2"])
            self.assertAlmostEqual(gauge["mean_K"],cut["surfaces"]["top"]["mean_K"])
            transfer = rows[2]["interval"]["contact_steps"][0]["skin_transfer"]["bar"]
            expected = .096
            self.assertAlmostEqual(transfer["wear"]["retained"]["slip_J"],expected,11)
            self.assertAlmostEqual(transfer["wear"]["retained"]["wear_m3"],.001*expected,12)
            self.assertGreater(transfer["spring_after_J"],0.)
            for j,parents in enumerate(transfer["chart"]["parent_faces"]):
                for i in parents:
                    atlas = gauge["radial_atlas"]
                    self.assertEqual(atlas["before"][int(i)],atlas["after"][j])

    @unittest.expectedFailure  # #2823
    def test_vanishing_panel(self):
        rows = project.run(twin(True),"partition_history")["history"]
        transfer = rows[2]["interval"]["contact_steps"][0]["skin_transfer"]["bar"]
        self.assertAlmostEqual(transfer["wear"]["retained"]["slip_J"],.096*.995**2,11)

    def test_bore(self):
        # A square bore's connected inner wall has no common interior
        # half-space. Compare a reversed face order and opposite diagonals
        # to four independent, planar perspective projections.
        old,new = [],[]
        centers = {}
        ring = np.array([[-1,-1,0],[1,-1,0],[1,1,0],[-1,1,0]],float)
        for i,a in enumerate(ring):
            b = ring[(i+1)%4]
            dz = np.array([0,0,2])
            panel = np.array([a,b,b+dz,a+dz])
            center = a+b+dz/2
            centers[str(i)] = center
            old.extend(panel[[[0,2,1],[0,3,2]]])
            # A parallel wall at 80% of the old distance.
            new.extend((center+.8*(panel-center))[[[0,3,1],[1,3,2]]])
        def skin(faces):
            t = np.stack(faces)
            n = np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0])
            return dict(tri=t,n=n/np.linalg.norm(n,axis=1)[:,None],material=["A"]*8)
        a,b = skin(old),skin(new[::-1])
        with self.assertRaisesRegex(ValueError,"no resolved"):
            kernel(a["tri"],a["n"])
        tags = [str(i//2) for i in range(8)]
        atlas = dict(before=tags,after=tags[::-1],centers_m=centers)
        donor,receiver = overlap(a,b,atlas,[(1.,None)])
        for rows,expected in ((donor,1.),(receiver,.64)):
            for j in range(8):
                for i in range(8):
                    value = sum(v for row in rows[3*j:3*j+3]
                                for k,v in row.items() if k//3==i)
                    self.assertAlmostEqual(value,expected if tags[i]==tags[7-j] else 0.,12)
