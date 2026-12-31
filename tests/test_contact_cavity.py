from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

import numpy as np

from benchmarks.cavity import case
from os_physics import field_store, solve
from os_physics.thermal import SIGMA


def cooled():
    base = case(7)
    shell = solve(dict(kind="mesh", frame="bench", shape=[3]*3, size_m=[.3]*3))
    thermal = dict(reference_K=300, fixed_K={}, conductivity_W_mK=[100.],
                   cavities=base["cavities"], nodal_power_W=[0.]*64+[.125]*8,
                   baths=[dict(faces=shell["faces"]["z-"][:2], temperature_K=290,
                               conductance_W_m2K=100)])
    patch = dict(faces=shell["faces"]["z+"], kn_Pa_m=1e10, kt_Pa_m=1e9, mu=.2,
                 preload_Pa=1e4, slope_W_KN=.001, bath_K=300)
    return dict(kind="surface_contact", structure=base["structure"], thermal=thermal,
                patches=[patch], steps=[{}])


class CooledCavity(TestCase):
    def test_transient(self):
        job = cooled()
        job["thermal"].update(times_s=[0, 1, 3], initial_K=[300]*64+[340]*8, capacity_J_m3K=[1e5])
        job["steps"] *= 2
        job["patches"][0]["bath_K"] = 310
        with TemporaryDirectory() as root:
            path = Path(root)/"run"
            opts = dict(revision="trial", source="synthetic")
            field_store.stream(path, job, stop=1, **opts)
            field_store.stream(path, job, resume=True, **opts)
            result = field_store.audit(path)
        self.assertAlmostEqual(result["source_J"], 3.)
        self.assertGreater(result["bath_out_J"], 0)
        self.assertLess(result["contact_out_J"][0], 0)
        self.assertAlmostEqual(sum(result["cavity_out_J"][0]), 0)
        self.assertGreater(sum(result["cavity_out_J"][0][12:]), 0)
        self.assertAlmostEqual(result["imbalance_J"], 0)

    def test_black_wall(self):
        job = cooled()
        job["thermal"]["fixed_K"] = {str(i):300 for i in range(64)}
        row = solve(job)["history"][0]
        self.assertAlmostEqual(row["balance_W"], 0)
        self.assertAlmostEqual(sum(row["cavity_out_W"][0][12:]), 1)
        self.assertAlmostEqual(sum(row["bath_out_W"]), 10)
        self.assertAlmostEqual(sum(row["sink_W"]), -9)
        temp = np.asarray(row["temperature_K"])[64:]
        self.assertAlmostEqual(.6*SIGMA*6*.05**2*(temp.mean()**4-300**4), 1, places=4)

    def test_overlap(self):
        job = cooled()
        job["thermal"]["cavities"][0]["faces"].extend(job["patches"][0]["faces"])
        with self.assertRaisesRegex(ValueError, "separate"):
            solve(job)
