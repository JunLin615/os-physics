"""Rigidly transported exit port and matched homogeneous propagation."""
from importlib.util import find_spec
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from os_physics import relay_blocks, relay_bulk


class Slab(unittest.TestCase):
    def test_mean(self):
        mesh = dict(nodes_m=[[0,0,0],[1,0,0],[0,1,0],[0,0,1],[0,0,-3]],
                    tetrahedra=[[0,1,2,3],[0,2,1,4]])
        law = dict(index=1.5,reference_K=290,dn_dK=-1e-4)
        value = relay_bulk.index(law,mesh,[10.,30.],300)
        self.assertAlmostEqual(value["mean_K"],325)
        self.assertAlmostEqual(value["index"],1.4965)
        with self.assertRaises(ValueError):
            relay_bulk.index(dict(law,dn_dK=-1),mesh,[10.,30.],300)
        frame = dict(origin_nm=[1,2,3],u=[0,1,0],v=[0,0,1])
        np.testing.assert_allclose(relay_bulk.rear(dict(frame=frame),1e-6)["frame"]["origin_nm"],
                                   [1001,2,3])

    @unittest.skipUnless(find_spec("os_photonics"),"requires optional diffraction engine")
    def test_ports(self):
        from os_photonics.finite_aperture import solve
        frame = dict(origin_nm=[0,0,0],u=[1,0,0],v=[0,1,0])
        grid = dict(frame=frame,shape=[2,2],dx_nm=800,dy_nm=900,subcells=4)
        n = 1.45
        drive = dict(dx_nm=800,dy_nm=900,wavelength_nm=600,field_unit_v_m=1)
        wave = np.arange(8).reshape(2,2,2)*(1+.25j)
        def pairs(x):
            return np.stack([x.real,x.imag],axis=-1).tolist()
        direct = solve(source="unit",plane=dict(drive,n=n,ex=pairs(wave[...,0]),ey=pairs(wave[...,1])),
                       origin_nm=[0,0],target_origin_nm=[0,0],gap_nm=30000,
                       shape=[2,2],dx_nm=800,dy_nm=900,subcells=4)
        with TemporaryDirectory() as root:
            plane = dict(drive,rows_key=relay_blocks.store(root,[2,2],[wave]))
            row = dict(forward=plane,reverse=plane,forward_W=1,reverse_W=1,matched_bulk=dict(index=n))
            disk = dict(source="unit",revision="a",source_rows=1,block_rows=1,kernel_id=relay_blocks.kernel())
            relay_bulk.transmit(root,row,grid,relay_bulk.rear(grid,30e-6),disk)
            for side in ("forward","reverse"):
                field = relay_blocks.load(root,row[side]["rows_key"])
                for i,name in enumerate(("ex","ey")):
                    np.testing.assert_allclose(pairs(field[...,i]),direct["plane"][name],
                                               atol=1e-12,rtol=1e-10)
                self.assertEqual(row[side]["wavelength_nm"],600)
                self.assertGreater(row[side+"_W"],0)
            self.assertAlmostEqual(row["forward_W"]/row["reverse_W"],1)
