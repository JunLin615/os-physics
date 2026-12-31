"""Harmonic point actuation and force transmission through a fixed face."""
import json
import unittest

import numpy as np

from os_physics import examples
from os_physics.base_response import sparse_sweep, sweep


def phasor(fields, name, unit):
    return np.array(fields[name+"_real_"+unit])+1j*np.array(fields[name+"_imag_"+unit])


class NodalSweep(unittest.TestCase):
    def setUp(self):
        self.case = examples.load("analysis/base_sweep")
        self.case.update(drive_Hz=[5, 10], base_m_s2=[0, 0, .05], base_imag_m_s2=[0, 0, -.1],
                         nodal_loads=dict(nodes=[3, 1], forces_N=[[0, 0, 2], [0, 0, -1]],
                                          forces_imag_N=[[0, 0, 4], [0, 0, .5]]))

    def test_reaction(self):
        w = 2*np.pi*np.array(self.case["drive_Hz"])
        base = .05-.1j
        u = (2+4j-50*base)/(240000-20*w*w+1j*w*88)
        common = 50*base+10*(-w*w+2j*w)*u
        axial = 240000*(1+.0002j*w)*u
        # All fixed vertices feel inertia, only the origin carries
        # the axial stress. Node 1 also has an applied force.
        z = np.column_stack([common-axial, common+1-.5j, common])
        dense = sweep(**self.case)
        del self.case["counts"]
        sparse = sparse_sweep(**self.case, observe=[3])
        for run in (dense, sparse):
            json.dumps(run, allow_nan=False)
            self.assertEqual(run["nodal_loads"], self.case["nodal_loads"])
        low, full = dense["truncations"]
        self.assertTrue(low["support_reactions"]["truncated"])
        for result in (dense["direct"], full, sparse["direct"]):
            np.testing.assert_allclose(phasor(result, "relative", "m")[:, -1, 2], u)
            r = result["support_reactions"]
            self.assertFalse(r["truncated"])
            np.testing.assert_allclose(phasor(r, "forces", "N")[:, :, 2], z)
            np.testing.assert_allclose(phasor(r, "resultant", "N")[:, 2], z.sum(axis=1))
            np.testing.assert_allclose(phasor(r, "moment", "Nm")[:, 1], -z[:, 1])

    def test_dc(self):
        self.case.update(drive_Hz=[0], base_m_s2=[0]*3, support_nodes=[2, 1, 0])
        del self.case["base_imag_m_s2"]
        with self.assertRaisesRegex(ValueError, "forces_imag_N"):
            sweep(**self.case)
        del self.case["nodal_loads"]["forces_imag_N"]
        r = sweep(**self.case)["direct"]["support_reactions"]
        self.assertEqual(r["nodes"], [2, 1, 0])
        np.testing.assert_allclose(r["resultant_real_N"], [[0, 0, -1]], atol=1e-14)
        np.testing.assert_allclose(r["moment_real_Nm"], [[0, -1, 0]], atol=1e-14)

    def test_invalid(self):
        for change in (dict(nodes=[1, 1]), dict(forces_imag_N=[[1]]), dict(force_N=None)):
            with self.assertRaisesRegex(ValueError, "nodal_loads"):
                sweep(**dict(self.case, nodal_loads=dict(self.case["nodal_loads"], **change)))
