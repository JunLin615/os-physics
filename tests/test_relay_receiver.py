"""Equivalent P2 loads and optional synthetic, two-sided hot relay."""
from importlib.util import find_spec
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from os_physics import relay_blocks, relay_receiver, thermal_relay


class Receiver(unittest.TestCase):
    def test_load_moments(self):
        rows = np.array([[.7,.25,.05,2],[.2,.7,.1,3],[.1,.4,.5,4]])
        totals = {}
        for sample in rows:
            relay_receiver.accumulate(totals,[dict(faces=[[3,8,5]],samples_W=[sample])])
        load, = relay_receiver.equivalent(totals)
        self.assertEqual(load["faces"],[[3,8,5]])
        def moments(data):
            x,y,_,watts = np.array(data).T
            return np.array([x*0+1,x,y,x*y,x*x,y*y])@watts
        np.testing.assert_allclose(moments(load["samples_W"]),moments(rows),rtol=1e-14)

    def test_delta(self):
        with TemporaryDirectory() as root:
            a = np.arange(15.).reshape(5,3,1)
            def put(x):
                return relay_blocks.store(root,[5,3],[x[:1],x[1:]],1)
            self.assertEqual(relay_receiver.delta(root,put(a),put(a[::-1]),2),3*(12+6+0+6+12))

    @unittest.skipUnless(all(find_spec(pkg) for pkg in ("os_mech","os_render","os_photonics","shapely")),
                         "optional CAD and diffraction engines")
    def test_receiver(self):
        job = json.loads(subprocess.check_output([sys.executable,"benchmarks/relay_mask.py"]))
        sheet = job["sheets"][0]
        sheet["directional_masks"] = dict(front=sheet.pop("masks"))
        sheet["station"]["thermal_rounds"] = 1
        job["iterations"] = 3
        direct = thermal_relay.solve(**job)
        with TemporaryDirectory() as root:
            cache = dict(root=root,revision="test",source_rows=1,block_rows=1,receiver_rows=1)
            for drive in job["drives"]:
                p = drive["plane"]
                data = np.stack([p.pop(k) for k in ("ex","ey")],axis=-2)
                p["rows_key"] = relay_blocks.store(root,data.shape[:2],[data[...,0]+1j*data[...,1]])
            job["field_cache"] = cache
            run = thermal_relay.solve_cached
            full = run(**job)
            partial = run(**dict(job,iterations=1))
            cp = json.loads(json.dumps(partial["checkpoint"]))
            self.assertEqual(full,run(**dict(job,iterations=2),checkpoint=cp))
            for left,right in zip(full["sheets"],direct["sheets"],strict=True):
                for name in ("front_W","back_W","absorbed_W","forward_W","reverse_W","blocked_W"):
                    np.testing.assert_allclose(left[name],right[name],rtol=1e-10,atol=1e-15)
                for n,key in enumerate(left["receiver_keys"]):
                    x = relay_blocks.load(root,key,5)
                    np.testing.assert_allclose(x[...,1],right["back_coverage" if n else "coverage"],atol=1e-12)
                    self.assertTrue(np.all(x[...,4][x[...,1]>0]>300))
            for key in (cp["state"]["history"][0]["heat_keys"][0],job["drives"][0]["plane"]["rows_key"]):
                path = Path(root)/(key+".npy")
                data = path.read_bytes()
                path.write_bytes(data+b"x")
                with self.assertRaisesRegex(ValueError,"changed"):
                    run(**job,checkpoint=cp)
                path.write_bytes(data)
            sheet["rear_depth_m"] = .02
            job["detector"] = dict(near=1,far=0,origin_m=[.04,.0002,.0031],direction=[-1,0,0],
                                   axes=[[0,1,0],[0,0,1]],baseline_m=.024)
            response = run(**job)
            sample, = response["detector"]["samples"]
            self.assertTrue(sample["detected"])
            np.testing.assert_allclose(sample["reading_rad"],np.add(sample["rigid_reading_rad"],
                                                                    sample["shape_contribution_rad"]))
            rear = response["sheets"][0]
            self.assertEqual(rear["rear_chart"]["v"],[0,0,-1])
            self.assertGreater(rear["back_absorbed_W"],0)
            self.assertLess(abs(rear["thermal_mapping_error_W"]),1e-14)
            with self.assertRaisesRegex(ValueError,"changed"):
                run(**job,checkpoint=cp)
