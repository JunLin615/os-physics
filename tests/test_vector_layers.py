import unittest

import numpy as np

from os_physics import examples, hot_etalon


def boundary(layers, angles, delta):
    # Independent tangential electric and rotated magnetic field transfer.
    matrix = np.eye(4)
    for layer, angle, split in zip(layers, angles, delta):
        c,s = np.cos(angle),np.sin(angle)
        Q = np.array([[c,-s],[s,c]])
        n = layer["n"]+1j*layer.get("k",0)+np.array([0,split])
        phase = 2*np.pi*n*layer["thickness_m"]/500e-9
        C = Q@np.diag(np.cos(phase))@Q.T
        S = -1j*np.sin(phase)
        matrix = matrix@np.block([[C,Q@np.diag(S/n)@Q.T],[Q@np.diag(S*n)@Q.T,C]])
    A,B = np.split(matrix@np.vstack([np.eye(2)]*2),2)
    t = np.linalg.solve(A+B,[2.,0.])
    return A@t-[1,0],t


class VectorLayers(unittest.TestCase):
    def setUp(self):
        j = self.job = examples.load("analysis/hot_backing")
        j["optics"]["packet"]["plane"].update(dx_nm=1e9,dy_nm=1e9)
        j["steps"][0]["power_factor"] = 0
        self.laws = [dict(source="synthetic",axis_rad=[[.4,.7]],delta_n=[[.04,.09]]),
                     dict(source="synthetic",axis_rad=-.35,delta_n=.13),
                     dict(source="synthetic",axis_rad=.19,delta_n=.021)]
        j["spatial"] = dict(lateral=dict(vector_ports=True,principal=self.laws,
            padding=3,tolerance=1e-13,max_rounds=350))

    def test_mixed(self):
        r = hot_etalon.solve(**self.job)["final_unit_response"]
        for i in range(2):
            expected = boundary(self.job["optics"]["layers"],[[.4,.7][i],-.35,.19],
                                [[.04,.09][i],.13,.021])
            for name,field in zip(("reflected","transmitted"),expected):
                a = np.array(r[name+"_xy_V_m"])[:,0,i]
                np.testing.assert_allclose((a[:,0]+1j*a[:,1])/2e6,field,atol=1e-10)
        self.assertLess(abs(r["imbalance_W"])/r["incident_W"],1e-11)

    def test_grid_restrictions(self):
        self.laws[0]["slope_xy"] = [[.1,0],[0,0]]
        with self.assertRaisesRegex(ValueError,"walk-off"):
            hot_etalon.solve(**self.job)
        self.laws[0]["axis_rad"] = [1.]
        with self.assertRaisesRegex(ValueError,"pixel"):
            hot_etalon.solve(**self.job)

    def test_strain(self):
        job = examples.load("analysis/hot_backing")
        backing = job["spatial"].pop("backing")
        backing["structure"]["order"] = 2
        backing["membrane"] = dict(thickness_m=1e-7,stress_Pa=[4e7,0,1e7])
        job["spatial"] = dict(backing=backing,lateral=dict(
            vector_ports=True,padding=3,tolerance=1e-11,max_rounds=250))
        job["coupling"][0]["principal_per_strain"] = dict(source="synthetic",coefficient=2.)
        r = hot_etalon.solve(**job)["steps"][0]
        law = r["principal"][0]
        xx,yy,gamma = np.moveaxis(r["backing"]["strain_xy"],-1,0)
        phase = np.exp(2j*np.asarray(law["axis_rad"]))
        np.testing.assert_allclose(phase*law["delta_n"],2*(xx-yy+1j*gamma),atol=1e-16)
        self.assertGreater(np.linalg.norm(law["delta_n"]),1e-8)
        self.assertAlmostEqual(sum(r["optical_node_W"]),r["absorbed_W"],places=14)
