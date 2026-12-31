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

    def moving_job(self):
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
        return job

    def test_moving_interception(self):
        result = solve(self.moving_job())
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

    def test_same_face_return(self):
        # z = -2(x-.45)^2. At x=.7 the reflected ray travels along -x,
        # over the apex, to x=.2. Swap local axes to exercise both charts.
        stage = dict(source="synthetic", pitch_m=[.2,.2], pixel_W=[[[2.]]])
        for face in ([0,1,2], [0,2,1]):
            spec = dict(frame="cell", origin_m=[.6,0,-1],
                nodes_m=[[0,0,0], [1,0,0], [0,1,0]], faces=[face],
                absorptance=[.5], max_hits=3, displacement_m=[[0,0,-.405],[0,0,-.605],[0,0,-.405]],
                mid_edges=[[1,2], [2,0], [0,1]], mid_displacement_m=[[0,0,-.005],[0,0,-.405],[0,0,-.005]])
            report = instrument.solid_stop(stage, 0, **spec)
            first, second = report["paths"][0]["hits"]
            np.testing.assert_allclose(first["point_m"], [.7,.1,-.125])
            np.testing.assert_allclose(second["point_m"], [.2,.1,-.125])
            np.testing.assert_allclose(second["direction"], [0,0,-1], atol=1e-13)
            self.assertEqual(report["absorbed_W"], [1.5])
            self.assertEqual(report["escaped_W"], .5)
            # A tilted collector z=x-.55 intercepts the second leg first.
            spec["nodes_m"].extend([[0,0,-.55], [1,0,.45], [0,1,-.55]])
            spec["faces"].append([3,4,5])
            spec["absorptance"].append(1.)
            spec["displacement_m"].extend([[0,0,0]]*3)
            spec["mid_edges"].extend([[3,4],[4,5],[5,3]])
            spec["mid_displacement_m"].extend([[0,0,0]]*3)
            blocked = instrument.solid_stop(stage, 0, **spec)
            self.assertEqual(blocked["absorbed_W"], [1.,1.])
            np.testing.assert_allclose(blocked["paths"][0]["hits"][1]["point_m"], [.425,.1,-.125])

    def test_swept_rim(self):
        job = self.moving_job()
        job["seat"]["moves_m"][1][0] = -3e-6
        job["thermal"]["stop_refinements"] = 2
        result = solve(job)
        rows = result["contact"]["history"]
        audit = result["case"]["metadata"]["stop_refinement"]
        self.assertEqual(audit["inserted_s"], [[2.], [2.5]])
        self.assertEqual(audit["remaining_brackets_s"], [[2.,2.5]])
        self.assertEqual([r["time_s"] for r in result["optical_history"]], [1.,2.,2.5,3.])
        self.assertEqual(job["thermal"]["times_s"], [0,1,3])
        np.testing.assert_allclose([sum(r["solid_stops"]["beam"]["absorbed_W"]) for r in rows],
                                   [.3,.3,0,0])
        self.assertAlmostEqual(sum(r["input_J"]-sum(r["slip_work_J"]) for r in rows), .6)
        with TemporaryDirectory() as root:
            path = root+"/run"
            field_store.stream(path, result["case"], source="lens", revision="test")
            replay = field_store.audit(path)
            self.assertAlmostEqual(replay["source_J"], .6)
            self.assertAlmostEqual(replay["imbalance_J"], 0.)

    def test_hidden_corner_sweep(self):
        job = self.moving_job()
        # Near a vertex, both lateral endpoints clear the beam.
        job["thermal"]["sources"]["beam"]["solid_stop"]["origin_m"] = [.014899,-.0000997,-.01]
        job["seat"]["moves_m"] = [[0.,-6e-6,1e-6], [0.,6e-6,1e-6]]
        job["thermal"].update(stop_sweep_s=1., stop_refinements=1)
        result = solve(job)
        audit = result["case"]["metadata"]["stop_refinement"]
        self.assertEqual(audit["sweep_s"], [2.])
        self.assertEqual(audit["inserted_s"], [[1.5,2.5]])
        self.assertEqual(audit["remaining_brackets_s"], [[1.5,2.], [2.,2.5]])
        rows = result["contact"]["history"]
        np.testing.assert_allclose([r["input_J"]-sum(r["slip_work_J"]) for r in rows],
                                   [0.,0.,.15,0.,0.], atol=1e-13)
        ledger = audit["energy"]["beam"]
        self.assertAlmostEqual(ledger["incident_J"], 1.2)
        self.assertAlmostEqual(ledger["absorbed_J"], .15)
        self.assertAlmostEqual(ledger["escaped_J"], 1.05)
        self.assertEqual(ledger["unresolved_J"], 0.)
        with TemporaryDirectory() as root:
            path = root+"/run"
            field_store.stream(path, result["case"], source="lens", revision="test")
            replay = field_store.audit(path)
            self.assertAlmostEqual(replay["source_J"], ledger["absorbed_J"])
            self.assertAlmostEqual(replay["imbalance_J"], 0.)

    def test_initial_ramp(self):
        job = self.moving_job()
        job["thermal"]["sources"]["beam"]["solid_stop"]["origin_m"] = [.014899,-.0000959,-.01]
        job["seat"]["moves_m"] = [[0.,8e-6,2e-6]]
        job["thermal"].update(times_s=[0,1], stop_sweep_s=.25, stop_from_zero=True)
        result = solve(job)
        audit = result["case"]["metadata"]["stop_refinement"]
        self.assertEqual(audit["sweep_s"], [.25,.5,.75])
        self.assertEqual(audit["remaining_brackets_s"], [[.25,.5], [.5,.75]])
        self.assertAlmostEqual(audit["energy"]["beam"]["absorbed_J"], .075)
        rows = result["contact"]["history"]
        np.testing.assert_allclose([r["input_J"]-sum(r["slip_work_J"]) for r in rows],
                                   [0.,.075,0.,0.], atol=1e-13)
