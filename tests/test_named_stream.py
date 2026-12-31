import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch

from os_physics import examples, field_store, import_contact


class NamedStream(TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.path = Path(temp.name)/"pads"
        self.job = examples.load("analysis/import_contact")
        self.job["thermal"].update(times_s=[0, .1, .4, 1], initial_K=dict(hot=320, cold=290),
                                   capacity_J_m3K=dict(pad=1e6))
        self.job["observations"] = dict(pad=dict(face=["hot","joint"], datum=["cold","mount"]))
        self.opts = dict(analysis="import_contact", source="synthetic", revision="test")

    def test_named(self):
        with patch.object(import_contact, "model", side_effect=AssertionError):
            field_store.stream(self.path, self.job, stop=1, **self.opts)
        with self.assertRaisesRegex(ValueError, "not committed"):
            field_store.observe(self.path, stop=2)
        field_store.stream(self.path, self.job, resume=True, **self.opts)
        expected = import_contact.solve(**self.job)
        case = json.loads((self.path/"case.json").read_text())["case"]
        obs = case["metadata"].pop("observations")
        self.assertEqual(case, expected["case"])
        self.assertEqual(field_store.observe(self.path), expected["observations"])
        field_store.stream(self.path, case=dict(case, metadata=dict(case["metadata"], observations=obs)),
                           source="synthetic", revision="test", replay_from=1)
        self.assertAlmostEqual(field_store.audit(self.path)["imbalance_J"], 0)
        # A new sensor on the second body, without reading a whole result row.
        obs["pad"]["face"] = ["cold","joint"]
        wanted = import_contact.solve(**dict(self.job, observations=obs))["observations"]
        wanted["pad"]["history"] = wanted["pad"]["history"][1:2]
        step = self.path/"step-000000001"
        (step/"row.json").write_text("bad")
        self.assertEqual(field_store.observe(self.path, observations=obs, start=1, stop=2), wanted)
        (step/"field-0.npy").write_bytes(b"bad")
        with self.assertRaisesRegex(ValueError, "checksum"):
            field_store.observe(self.path, start=1, stop=2)

    def test_unsupported(self):
        for key in ("vibration", "instrument", "retrace"):
            with self.assertRaisesRegex(ValueError, "use solve"):
                import_contact.compile_case(**self.job, **{key: {}})
