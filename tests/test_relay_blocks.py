from importlib.util import find_spec
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from os_physics import relay_blocks as blocks, thermal_relay as relay


def frame(z):
    return dict(origin_nm=[0,0,z],u=[1,0,0],v=[0,.96,.28])


def drive():
    return dict(plane=dict(ex=[[[1,0]],[[0,1]],[[1,1]]],ey=[[[0,.2]],[[.1,0]],[[0,0]]],
        dx_nm=500,dy_nm=500,wavelength_nm=500,field_unit_v_m=20),frame=frame(0))


def target(z):
    return dict(frame=frame(z),shape=[3,1],dx_nm=500,dy_nm=500,subcells=2)


class Blocks(unittest.TestCase):
    def test_incomplete_and_corrupt(self):
        with TemporaryDirectory() as root:
            chunk = np.ones((1,1,2),complex)
            with self.assertRaisesRegex(ValueError,"incomplete"):
                blocks.store(root,[2,1],[chunk])
            key = blocks.store(root,[2,1],[chunk,chunk])
            with (Path(root)/(key+".npy")).open("ab") as f:
                f.write(b"x")
            with self.assertRaisesRegex(ValueError,"changed"):
                blocks.load(root,key)

    @unittest.skipUnless(find_spec("os_photonics"),"optional diffraction")
    def test_two_directions(self):
        with TemporaryDirectory() as root:
            d = drive()
            p = d["plane"]
            data = np.stack([relay._complex(p[k],(3,1)) for k in ("ex","ey")],axis=-1)
            key = blocks.store(root,[3,1],[data[:2],data[2:]])
            disk = dict(p,rows_key=key)
            del disk["ex"],disk["ey"]
            for reverse in (False,True):
                grid = target(-4000 if reverse else 4000)
                opts = dict(source="synthetic",drives=[dict(d,plane=disk),dict(d,phase_rad=np.pi/2)],
                    target=grid,revision="v1",reverse=reverse,source_rows=2,block_rows=2,
                    kernel_id=blocks.kernel())
                wave,branch = blocks.propagate(root,**opts)
                direct = relay._hop("synthetic",p,d["frame"],grid,reverse,True)
                np.testing.assert_allclose(wave,direct*(1+1j),atol=1e-13)
                np.testing.assert_allclose(branch,relay._watts(direct,grid).sum(),rtol=1e-12,atol=0)
                with patch.object(blocks,"_hop",side_effect=AssertionError):
                    blocks.propagate(root,**dict(opts,block_rows=1))
                    for change in [dict(kernel_id="new"),dict(revision="v2"),dict(source_rows=1)]:
                        with self.assertRaises(AssertionError):
                            blocks.propagate(root,**dict(opts,**change))

    @unittest.skipUnless(find_spec("os_photonics"),"optional diffraction")
    def test_mapped_restart(self):
        sheets = [dict(grid=target(z),reflectance=.16,station=dict(pick=dict(instance=i),
                  coherent_cells=True,absorptance=.2)) for i,z in enumerate((4000,9000))]
        job = dict(source="synthetic",packet={},drives=[drive()],sheets=sheets,
                   iterations=4,tolerance_V_m=1e-15,tolerance_W=1e-30,normal_flux=True)

        def flat(packet,source,plane,watts,**kw):
            return dict(solution={},screen=dict(mode_fraction=[[1]]*3,phase_rad=[[0]]*3),
                audit=dict(coverage=[[1]]*3,absorbed_W=float(watts.sum()*.2),
                           thermal_increment_W=float(watts.sum()*.2)))

        with patch.object(relay.pupil_train,"_screen",flat), TemporaryDirectory() as root:
            cache = dict(root=root,revision="v1",source_rows=1,block_rows=1)
            direct = relay.solve(**job)
            full = relay.solve_cached(**job,field_cache=cache)
            half = relay.solve_cached(**dict(job,iterations=2),field_cache=cache)
            cp = json.loads(json.dumps(half["checkpoint"]))
            self.assertNotIn("incoming",cp["state"])
            with patch.object(blocks,"_hop",side_effect=AssertionError):
                resumed = relay.solve_cached(**dict(job,iterations=2),field_cache=cache,checkpoint=cp)
            self.assertEqual(resumed,full)
            for a,b in zip(full["sheets"],direct["sheets"]):
                for key in ("absorbed_W","forward_W","reverse_W","front_W","back_W"):
                    np.testing.assert_allclose(a[key],b[key],rtol=1e-12,atol=0)
            with patch.object(blocks,"kernel",return_value="new"), self.assertRaisesRegex(ValueError,"changed"):
                relay.solve_cached(**job,field_cache=cache,checkpoint=cp)
            key = cp["state"]["incoming_keys"][1][0]
            with (Path(root)/(key+".npy")).open("ab") as f:
                f.write(b"x")
            with self.assertRaisesRegex(ValueError,"changed"):
                relay.solve_cached(**job,field_cache=cache,checkpoint=cp)
