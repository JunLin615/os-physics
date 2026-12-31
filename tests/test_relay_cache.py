import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from os_physics import relay_field, thermal_relay


class RelayCache(unittest.TestCase):
    def test_direction_and_integrity(self):
        def wave(*args, normal, window, reverse=False):
            return np.broadcast_to([1,0,0,2 if reverse else 1], (*window[1],4))

        target = dict(shape=[3,2],dx_nm=1e9,dy_nm=1e9)
        d = dict(plane=dict(wavelength_nm=500), frame={})
        opts = dict(source="s", drives=[d], target=target, revision="r", block_rows=2)
        with tempfile.TemporaryDirectory() as root, patch.object(relay_field,"_hop",wave):
            original, branch = relay_field.cached(root,**opts)
            path, = Path(root).iterdir()
            with patch.object(relay_field,"_hop",side_effect=AssertionError):
                hit,p = relay_field.cached(root,**dict(opts,block_rows=1))
                np.testing.assert_array_equal(hit,original)
                self.assertEqual(p,branch)
            reverse,_ = relay_field.cached(root,reverse=True,**opts)
            np.testing.assert_allclose(reverse[...,3],2)
            for change in [dict(reverse=True),dict(revision="b"),dict(source="x"),
                           dict(target=dict(target,dx_nm=2)),dict(drives=[dict(d,phase_rad=1)])]:
                with self.assertRaises(ValueError):
                    relay_field.read(path,**dict(opts,**change))
            data = np.load(path/"field-1.npy",mmap_mode="r+")
            data[0,0,0] += 1
            data.flush()
            with self.assertRaises(ValueError):
                relay_field.cached(root,**opts)

    def test_separate_apertures(self):
        # The combined solution must include the opposite face even on the dark side.
        def screen(packet,source,probe,power,shared,visit,blockers_m):
            old,new = shared
            flux = 0 if blockers_m else power
            new[visit] = flux
            return flux+old.get(1-visit,0)
        mask = [dict(triangles_m=[[[0,0,0],[1,0,0],[0,1,0]]])]
        with patch.object(thermal_relay.pupil_train,"_screen",screen):
            for direction, expected in [("front",3),("back",2)]:
                result = thermal_relay._two_screens(None,"s",None,[2,3],{},
                    {direction:mask},None,{})
                self.assertEqual(result["front"],expected)
                self.assertEqual(result["back"],expected)
