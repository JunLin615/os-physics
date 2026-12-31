import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

import numpy as np

from benchmarks.nonmatching import contact
from os_physics import examples, field_store, solve


class Stream(TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)/"run"
        self.case = examples.load("surface_contact")
        self.case["thermal"].update(initial_K=[320.]*8, capacity_J_m3K=[1e6], times_s=[0,.1,1,2])
        self.case.update(friction_heat_to_faces=[.8], pair_limit_m=[1e-7], clip_normal=True)
        self.opts = dict(source="synthetic", revision="test")

    def stream(self, **kwargs):
        return field_store.stream(self.root, self.case, **kwargs, **self.opts)

    def test_resume(self):
        self.case["slip_substeps"] = 3
        result = solve(self.case)
        self.stream(stop=2)
        self.assertFalse((self.root/"step-000000002").exists())
        self.assertEqual(self.stream(resume=True)["start"], 2)
        self.assertTrue(self.stream(replay_from=1)["replay"])
        for i, row in enumerate(result["history"]):
            step = self.root/f"step-{i:09d}"
            saved = json.loads((step/"row.json").read_text())
            saved.pop("relative_m")
            self.assertEqual(row, saved)
            np.testing.assert_equal(field_store.array(step, "temperature"), row["temperature_K"])

    def test_nonmatching(self):
        self.case = contact(1, 2)
        self.case["thermal"].update(conductivity_W_mK=[np.diag([12.,8.,6.]).tolist()],
                                    capacity_J_m3K=[1e6], initial_K=[320]*8+[290]*18,
                                    times_s=[0,.1,1], fixed_K={})
        self.case["steps"] *= 2
        self.stream(stop=1)
        self.stream(resume=True)
        self.stream(replay_from=0)
        self.assertEqual(solve(self.case)["history"][1],
                         json.loads((self.root/"step-000000001"/"row.json").read_text()))

    def test_corrupt(self):
        self.stream(stop=1)
        with self.assertRaises(FileExistsError):
            self.stream()
        self.case["thermal"]["times_s"][1] = .2
        with self.assertRaisesRegex(ValueError, "changed"):
            self.stream(resume=True)
        self.case["thermal"]["times_s"][1] = .1
        (self.root/"step-000000000"/"field-0.npy").write_bytes(b"truncated")
        with self.assertRaisesRegex(ValueError, "checksum"):
            self.stream(resume=True)

    def test_interrupted_write(self):
        from unittest.mock import patch

        write = field_store.write
        def interrupt(path, *args, **kwargs):
            write(path, *args, **kwargs)
            if (self.root/"step-000000000").exists():
                raise OSError("disk full")

        with patch.object(field_store, "write", side_effect=interrupt):
            with self.assertRaisesRegex(OSError, "disk full"):
                self.stream()
        self.assertFalse((self.root/"step-000000001").exists())
        self.assertEqual(self.stream(resume=True)["start"], 1)
        self.stream(replay_from=0)

    def test_energy_split(self):
        self.case["ties"] = [dict(a=[[0,2,6]], b=[[1,3,7]], stiffness_N_m=1.e4,
                                  capacity_J_K=.3, conductance_W_K=.01)]
        self.case["steps"][1]["extra_power_W"] = [.125]*8
        self.case["thermal"]["capacity_law"] = dict(reference_K=[300], slope_J_m3K2=[1.e4],
                                                     range_K=[[280,350]])
        self.stream()
        r = field_store.audit(self.root, start=1)
        self.assertAlmostEqual(r["source_J"], .9)
        self.assertNotEqual(r["tie_storage_J"], 0.)
        self.assertGreater(r["slip_work_J"], 0.)
        self.assertAlmostEqual(r["friction_deposited_J"], .8*r["slip_work_J"])
        self.assertAlmostEqual(r["friction_external_J"], .2*r["slip_work_J"])
        self.assertAlmostEqual(r["enthalpy_change_J"], r["summed_storage_J"])
        self.assertAlmostEqual(r["imbalance_J"], 0)

    def test_internal(self):
        self.case = contact(1, 2)
        self.case["thermal"].update(capacity_J_m3K=[1e6], initial_K=[320]*8+[290]*18,
                                    times_s=[0,.1], fixed_K={})
        self.stream()
        r = field_store.audit(self.root)
        self.assertGreater(r["contact_out_J"][0], 0)
        self.assertAlmostEqual(r["rejected_J"], 0)
        self.assertAlmostEqual(r["imbalance_J"], 0)
