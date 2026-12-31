from tempfile import TemporaryDirectory
import unittest

import numpy as np

from os_physics import examples, field_store, instrument, solve


class LensStop(unittest.TestCase):
    def test_saddle_mirror(self):
        # z = .2*x*y on a single triangle. At (.2,.3) the exact gradient
        # is (.06,.04) even though all vertex heights are zero.
        stage = dict(source="synthetic", pitch_m=[.4,.6], pixel_W=[[[2.]]])
        report = instrument.solid_stop(stage, 0, frame="cell", origin_m=[0,0,-1],
            nodes_m=[[0,0,0], [1,0,0], [0,1,0]], faces=[[0,1,2]],
            absorptance=[.25], max_hits=2, displacement_m=[[0,0,0]]*3,
            mid_edges=[[1,2], [2,0], [0,1]], mid_displacement_m=[[0,0,.05],[0,0,0],[0,0,0]])
        hit = report["paths"][0]["hits"][0]
        np.testing.assert_allclose(hit["point_m"], [.2,.3,.012])
        normal = np.array([-.06,-.04,1.])
        np.testing.assert_allclose(hit["direction"], [0,0,1]-2*normal/(normal@normal))
        self.assertEqual(report["escaped_W"], 1.5)
        self.assertEqual(report["fluxes"][0]["inward_W_m2"], 1.)

    def test_moving_interception(self):
        job = examples.load("lens_seat")
        job.update(shape=[3,6,1], seat_bands=2, order=2)
        job["refraction"]["quadratic"] = True
        job["seat"]["moves_m"] = [[5e-6,0,1e-6], [-5e-6,0,1e-6]]
        job["seat"]["barrel"] = dict(height_m=.006, layers=1, conductivity_W_mK=15.,
            radial_bands=1, sector_splits=1, capacity_J_m3K=2e6, initial_K=300.,
            conductance_W_m2K=500., material=dict(E_Pa=2e9,nu=.3,rho_kg_m3=2000.,alpha_per_K=1e-5))
        stage = dict(source="synthetic", pitch_m=[.0002,.0002], pixel_W=[[[.4]]])
        # Launch at the hexagon rim. The contact side moves across the ray.
        beam = dict(stage=stage, port=0, frame="cell", geometry="coupled",
                    origin_m=[.0149-.001/np.sqrt(3),.0009,-.01],
                    targets=dict(barrel_contact=.75), max_hits=2)
        job["thermal"].update(order=2, times_s=[0,1,3], sources=dict(beam=dict(solid_stop=beam)))
        result = solve(job)
        for row, watts, dt in zip(result["contact"]["history"], [.3,0.], [1.,2.], strict=True):
            report = row["solid_stops"]["beam"]
            self.assertAlmostEqual(report["escaped_W"], .4-watts)
            self.assertAlmostEqual(sum(report["absorbed_W"]), watts)
            self.assertAlmostEqual(row["input_J"]-sum(row["slip_work_J"]), dt*watts)
            self.assertAlmostEqual(row["imbalance_J"], 0.)
        with TemporaryDirectory() as root:
            path = root+"/run"
            field_store.stream(path, result["case"], source="lens", revision="test")
            audit = field_store.audit(path)
            self.assertAlmostEqual(audit["source_J"], .3)
            self.assertAlmostEqual(audit["imbalance_J"], 0.)
