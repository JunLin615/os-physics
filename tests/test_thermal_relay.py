import json
from importlib.util import find_spec
import unittest
from unittest.mock import patch

import numpy as np

from os_physics import thermal_relay as relay


class Relay(unittest.TestCase):
    def test_splitter(self):
        # Counterpropagating fields, arbitrary reflection displacement.
        f = np.array([[[1+2j,.5j]]])
        b = np.array([[[-1j,1]]])
        p,m = relay._scatter(f,b,.13,.42,np.exp(1j*np.array([[.7]])),np.ones((1,1)))
        np.testing.assert_allclose(abs(p)**2+abs(m)**2,.87*(abs(f)**2+abs(b)**2))

    @unittest.skipUnless(find_spec("os_photonics"),"optional diffraction")
    def test_alternating_sweeps(self):
        from os_photonics.aperture_return import solve
        def frame(z):
            return dict(origin_nm=[0,0,z],u=[1,0,0],v=[0,1,0])
        drive = dict(plane=dict(ex=[[[1,0]],[[0,1]]],ey=[[[0,.2]],[[.1,0]]],
                    dx_nm=500,dy_nm=500,wavelength_nm=500,field_unit_v_m=20),frame=frame(0))
        grids = [dict(frame=frame(z),shape=[2,1],dx_nm=500,dy_nm=500,subcells=3)
                 for z in (4000,9000)]
        sheets = [dict(grid=g,reflectance=.16,station=dict(pick=dict(instance=i),
                  coherent_cells=True,absorptance=.2)) for i,g in enumerate(grids)]
        data = dict(source="synthetic",packet={},drives=[drive],sheets=sheets,
                    iterations=30,tolerance_V_m=1e-13,tolerance_W=1e-26)
        other = solve(**drive,source="synthetic",screens=[dict(g,r=[0,.4],t=[.8,0]) for g in grids],
                      max_sweeps=30,tolerance_V_m=1e-14)
        def flat(packet,source,plane,watts,**kw):
            return dict(solution={},screen=dict(mode_fraction=[[1],[1]],phase_rad=[[0],[0]]),
                audit=dict(coverage=[[1],[1]],absorbed_W=float(watts.sum()*.2),
                           thermal_increment_W=float(watts.sum()*.2),thermal_mapping_error_W=0,unreturned_W=0))
        with patch.object(relay.pupil_train,"_screen",flat):
            result = relay.solve(**data)
            normal = relay.solve(**data,normal_flux=True)
            tiled = relay.solve(**data,normal_flux=True,tile_rows=1,tile_budget=1)
            self.assertTrue(tiled["partial_sweep"])
            for _ in range(60):
                tiled = relay.solve(**data,normal_flux=True,tile_rows=1,tile_budget=3,
                    checkpoint=json.loads(json.dumps(tiled["checkpoint"])))
                if tiled["converged"]:
                    break
            self.assertEqual(tiled,normal)
            # Pause between hot solves and propagation. Resuming the same
            # sweep must use both saved screens even across a JSON boundary.
            with patch.object(relay.pupil_train,"_screen",side_effect=flat) as calls:
                partial = relay.solve(**dict(data,iterations=1),tile_rows=1,tile_budget=3)
                self.assertEqual(calls.call_count,2)
                resumed = relay.solve(**dict(data,iterations=1),
                    checkpoint=json.loads(json.dumps(partial["checkpoint"])))
                self.assertEqual(calls.call_count,2)
                self.assertEqual(resumed,relay.solve(**dict(data,iterations=1)))
            bounded = relay.solve(**data,history_limit=1)
            self.assertEqual(bounded["completed"],len(result["history"]))
            self.assertEqual(bounded["history"],result["history"][-1:])
            first = relay.solve(**dict(data,iterations=2))
            state = json.loads(json.dumps(first["checkpoint"]))
            self.assertEqual(relay.solve(**data,checkpoint=state),result)
            with self.assertRaisesRegex(ValueError,"changed"):
                relay.solve(**dict(data,drives=[dict(drive,phase_rad=1)]),checkpoint=state)
        self.assertTrue(result["converged"])
        self.assertGreater(result["sheets"][0]["back_W"],0)
        for name in ("ex","ey"):
            np.testing.assert_allclose(result["sheets"][-1]["forward"][name],
                other["transmitted"]["plane"][name],atol=1e-13)

    def test_oblique_te_tm(self):
        # Unit E, cos(theta)=0.6. Direction-normalized impedance times H.
        grid = dict(dx_nm=400,dy_nm=300)
        waves = np.array([[0,1,-.6,0],[.6,0,0,1]],complex)
        np.testing.assert_allclose(relay._watts(waves,grid),.6*1.2e-13/(2*376.730313))
        plus,minus = relay._scatter(waves,1j*waves,.1,.25,np.ones(2),np.ones(2))
        np.testing.assert_allclose(relay._watts(plus,grid)+relay._watts(minus,grid),
                                   1.8*relay._watts(waves,grid))
