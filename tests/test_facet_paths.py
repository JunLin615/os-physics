from importlib.util import find_spec
from pathlib import Path
import sys
from unittest.mock import patch
import unittest
import numpy as np

from os_physics import facet_paths as paths, pupil_heat


class Paths(unittest.TestCase):
    def test_polarization(self):
        unitary = np.vstack([np.eye(2),1j*np.array([[0,1],[1,0]])])/np.sqrt(2)
        matrix = paths._ports(paths._pairs(unitary))
        d = np.array([.6,0,-.8])
        (_,r,a),(_,t,b) = paths._scatter(d,np.array([0.,1.,0.]),np.array([0.,0.,1.]),matrix)
        np.testing.assert_allclose(r,[.6,0,.8])
        np.testing.assert_allclose(a,[0,1/np.sqrt(2),0])
        np.testing.assert_allclose(b,1j*np.array([.8,0,.6])/np.sqrt(2))
        self.assertAlmostEqual(paths._power(a)+paths._power(b),1.)
        with self.assertRaises(ValueError):
            paths._ports(paths._pairs(unitary*1.01))

    def test_lossless(self):
        w = [.1,.15,.75]
        a = np.array([[1,1j],[-1j,2],[0,0]])
        modes = pupil_heat.change_basis(a,w)
        np.testing.assert_allclose(modes[0],np.sqrt(w)@a)
        np.testing.assert_allclose(pupil_heat.change_basis(modes,w),a,atol=1e-15)
        self.assertAlmostEqual(paths._power(a),paths._power(modes))

    @unittest.skipUnless(find_spec("shapely"),"optional geometry")
    def test_quadratic(self):
        # Mean x^2 over a unit right triangle is 1/6.
        faces = [[0,1,2]]
        probes = []
        pupil_heat.deposit([[0,0,0],[1,0,0],[0,1,0]],faces,[.5,.5,0],[[1,0,0],[0,1,0]],
                           [1,1],np.ones((1,1)),1,probes=probes)
        heat = dict(temperature_K=[300,301,300],mid_edges=[[0,1],[0,2],[1,2]],
                    mid_temperature_K=[300.25,300,300.25])
        result = pupil_heat.mean_temperature(heat,faces,probes,(1,1))
        self.assertAlmostEqual(result[0][0],300+1/6)

    @unittest.skipUnless(all(find_spec("os_"+k) for k in ("mech","render","photonics","optics")),
                         "optional assembly and optics")
    def test_branches(self):
        with patch.object(sys,"path",[str(Path(__file__).resolve().parents[1]/"benchmarks"),*sys.path]):
            from benchmarks.facet_paths import example
        job = example()
        job["max_hits"] = 2
        r = paths.solve(**job)
        self.assertEqual([v["instance"] for v in r["visits"]],["fixed","slide","fixed"])
        self.assertAlmostEqual(r["absorbed_W"],.0002*(1-.89**2),15)
        self.assertAlmostEqual(r["truncated_W"],.0002*.89**2,15)
        for solution in r["solutions"].values():
            self.assertLess(abs(solution["mapping_error_W"]),1e-15)

    @unittest.skipUnless(all(find_spec(k) for k in ("os_mech","os_render","os_photonics","os_optics","shapely")),
                         "optional pupil engines")
    def test_return_modes(self):
        with patch.object(sys,"path",[str(Path(__file__).resolve().parents[1]/"benchmarks"),*sys.path]):
            from benchmarks.pupil_train import returns
        from os_physics.pupil_train import solve
        job = returns()
        for station in (job["first"],job["following"][0]["station"]):
            station.update(coherent_cells=True,retain_modes=True)
        result = solve(**job)
        self.assertTrue(result["feedback"]["converged"])
        for stage in result["stations"]:
            screen = stage["screen"]
            for row in screen["cell_modes"]:
                y,x = row["pixel"]
                np.testing.assert_allclose(row["xy"][0],
                    [screen["plane"][k][y][x] for k in ("ex","ey")],atol=1e-14)
                self.assertGreater(screen["visible_mean_P2_K"][y][x],300)
