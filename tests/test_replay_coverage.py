import unittest
from benchmarks.replay_all import ROOT, fixtures
from os_physics.project import analyses


class Coverage(unittest.TestCase):
    def test_named_inputs(self):
        def check_generator(name,*args):
            self.assertTrue((ROOT/"benchmarks"/(name+".py")).is_file())
        inputs = fixtures(check_generator)
        self.assertEqual(set(inputs), set(analyses()), "check benchmarks/replay_all.py coverage")
        for method, (_, path, unit) in inputs.items():
            self.assertTrue(path and unit, method)

    def test_model_inputs(self):
        from os_physics import capabilities
        from os_physics.project import loads
        inputs = {loads(path.read_text(encoding="utf8"))["kind"]
                  for path in (ROOT/"examples").glob("*.json")}
        self.assertEqual(inputs, set(capabilities()), "check examples model coverage")
