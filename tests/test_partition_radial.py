import unittest
import numpy as np
from os_physics import project
from os_physics._partition_radial import kernel,validate
from test_partition_gauges import shell_job


def radial(split=False):
    job = shell_job()
    job["gauges"] = {"top":["bar","A"]}
    for step in job["edits"][1:]:
        step["radial_origins_m"] = {"top":[.25,.25,.125]}
        step["advance"]["follower"]["split"] = split
    return job


class Central(unittest.TestCase):
    def test_transfer(self):
        rows = project.run(radial(),"partition_history")["history"]
        gauge = rows[1]["gauges"]["top"]
        self.assertAlmostEqual(gauge["materials"]["A"]["lost_m2"],0.)
        self.assertLess(gauge["area_m2"],gauge["materials"]["A"]["before_m2"])
        self.assertAlmostEqual(gauge["area_m2"],rows[1]["surfaces"]["top"]["area_m2"])
        record = rows[2]["interval"]["contact_steps"][0]["skin_transfer"]["bar"]
        self.assertAlmostEqual(record["wear"]["retained"]["slip_J"],.048)
        self.assertAlmostEqual(record["wear"]["removed"]["wear_m3"],0.)
        self.assertGreater(record["spring_after_J"],0.)

    def test_kernel(self):
        from os_physics.partition_surfaces import _exterior
        faces = list(_exterior(shell_job()["reference"]).values())
        tri,n = zip(*[(f[2],f[3]) for f in faces if f[1][0]=="bar"])
        origin = kernel(tri,n)
        validate(tri,n,origin)
        with self.assertRaisesRegex(ValueError,"ambiguous"):
            validate(tri+tri,n+n,origin)

    def test_panels(self):
        job = radial(True)
        for step in job["edits"][1:]:
            step["advance"]["follower"]["pairs"][0]["competition"] = "minimum_gap"
        rows = project.run(job,"partition_history")["history"]
        transfer = rows[2]["interval"]["contact_steps"][0]["skin_transfer"]["bar"]
        # Translation by 5 mm leaves a right triangle with both legs .995 m.
        self.assertAlmostEqual(transfer["wear"]["retained"]["slip_J"],.048*.995**2,12)
        self.assertAlmostEqual(sum(transfer["heat"]["retained"].values()),.048*.995**2,12)

    def test_seam(self):
        from os_physics._partition_radial import overlap
        a = np.array([[0.,0.,1.],[1.,0.,1.],[1.,1.,1.],[0.,1.,1.]])
        b = a*np.array([.5,.6,.7,.8])[:,None]
        def patch(x,index):
            t = x[index]
            n = np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0])
            return dict(tri=t,n=n/np.linalg.norm(n,axis=1)[:,None],material=["A"]*2)
        old = patch(a,[[0,1,2],[2,3,0]])
        new = patch(b,[[0,1,3],[1,2,3]])
        donors,receivers = overlap(old,new,np.zeros(3),[(1.,None)])
        # Crossing diagonals of the unit square divide the donor into quarters.
        for j in range(2):
            for i in range(2):
                self.assertAlmostEqual(sum(v for r in donors[3*j:3*j+3]
                                            for k,v in r.items() if k//3==i),.25,12)
            p,q,r = new["tri"][j]
            area = np.linalg.norm(np.cross(q-p,r-p))/2
            np.testing.assert_allclose([sum(row.values()) for row in receivers[3*j:3*j+3]],area/3)
