import unittest

from os_physics import examples, project


class WorkflowVariants(unittest.TestCase):
    def test_mounts(self):
        rows = examples.solve("analysis/mount_variants")["rows"]
        ref, symmetric, weak = (r["values"] for r in rows)
        for key, height, bath in [("post", .1, .2), ("direct", .02, 1.)]:
            # Steady differential mode: thermal conductance bath + 2 * link.
            for result, h in [(ref, bath), (weak, bath/2)]:
                self.assertAlmostEqual(result[key+"_steady_rad"], height*2e-5/.002/(h+.2))
            self.assertAlmostEqual(symmetric[key+"_steady_rad"], 0)
        self.assertIsNone(weak["post_sample_s"])
        self.assertIsNone(rows[-1]["delta"]["post_sample_s"])
        self.assertEqual(ref["direct_sample_s"], 1.)

    def test_save_and_check(self):
        job = examples.load("workflow/assembly")
        key = "steps/surface/fields/temperature_K/3"
        record = project.record(job, source="synthetic", revision="test", analysis="workflow",
                                readings={key: dict(unit="K", absolute=.01)})
        self.assertTrue(project.replay(record)["within"])
        record["case"]["inputs"]["part"]["conductivity_W_mK"] = [50]
        self.assertFalse(project.replay(record)["within"])

    def test_named_error(self):
        with self.assertRaisesRegex(ValueError, "variant bad.*workflow step surface"):
            project.run(dict(analysis="workflow", base=examples.load("workflow/assembly"),
                             variants={"bad":{"steps/2/case/frame":"other"}},
                             metrics=["steps/full/fields/balance_W"]), "variants")
