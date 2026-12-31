import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from os_physics import field_store, relay_field, thermal_relay


class RelayMasks(unittest.TestCase):
    def test_relative(self):
        identity = np.eye(3)
        poses = dict(a=dict(rotation=[[0,-1,0],[1,0,0],[0,0,1]], translation_m=[1,2,0]),
                     b=dict(rotation=identity, translation_m=[0,1,0]))
        xyz = np.array([[[1,1,0],[1,2,0],[2,2,0]]])
        for owner, first in [(None,[-1,0,0]), ("a",[1,1,0]), ("b",[0,0,0])]:
            mask = dict(triangles_m=xyz, owner=owner)
            out = thermal_relay.mask_triangles([mask], "a", poses)
            np.testing.assert_allclose(out[0][0], first)
        with self.assertRaises(ValueError):
            thermal_relay.mask_triangles([dict(mask,owner="c")],"a",poses)

    def test_rows(self):
        windows = []
        def wave(*args, normal, window):
            windows.append(window)
            return np.broadcast_to([1,0,0,1], (*window[1],4))
        target = dict(shape=[5,3],dx_nm=1e9,dy_nm=1e9)
        d = dict(plane=dict(wavelength_nm=500),frame={})
        with tempfile.TemporaryDirectory() as root, patch.object(relay_field,"_hop",wave):
            path = root+"/output"
            relay_field.write(path, source="test", drives=[d,dict(d,phase_rad=np.pi/2)],
                              target=target, revision="test", block_rows=2)
            self.assertEqual(windows[::2], [([0,0],[2,3]),([2,0],[2,3]),([4,0],[1,3])])
            np.testing.assert_allclose(field_store.array(path,"normal_W"), 1/376.730313)
            np.testing.assert_allclose(field_store.array(path,"Ex")[4,0], [1,1])
            np.testing.assert_allclose(field_store.array(path,"Hy")[4,0], np.ones(2)/376.730313)
