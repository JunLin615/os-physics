import json
from pathlib import Path
import unittest

import numpy as np

from os_physics.project import run


class EventStats(unittest.TestCase):
    def setUp(self):
        model = json.loads((Path(__file__).parents[1]/"examples/sliding_passive.json").read_text())
        for key in ("thermal_closure_m_K","passive_tolerance_K","feedback_iterations"):
            del model[key]
        self.model = model
        model["closure_m"] = [[1e-6,-1e-6],[-1e-6,-1e-6],[1e-6,-1e-6],[-1e-6,-1e-6]]
        path = "closure_m/3/0"
        self.study = dict(source="synthetic", model=model, parameters={path:"m"},
                          samples=[dict(probability=p, values={path:v})
                                   for p,v in [(.5,-1e-6),(.25,-3e-6),(.25,1e-6)]],
                          readings={"energy/total/dissipation_J":"J"},
                          contact_events=[dict(point=0,transition="release",occurrence=n)
                                          for n in (1,2,3)])

    def test_conditional(self):
        data = run(self.study,"ensemble")
        first, second, third = data["contact_events"]
        self.assertEqual(first["probability"],1)
        self.assertEqual(second["times_s"],[1.5,1.25,None])
        self.assertEqual(second["probability"],.75)
        self.assertAlmostEqual(second["conditional_mean_s"], 4.25/3)
        self.assertAlmostEqual(second["conditional_std_s"], np.sqrt(2)/12)
        self.assertEqual(third["probability"],0)
        self.assertIsNone(third["conditional_mean_s"])
        self.assertIsNone(third["conditional_std_s"])
        self.assertEqual(len(data["samples"]),3)

    def test_unresolved(self):
        self.model.update(thermal_closure_m_K=[[-2e-6,0,0,0,0],[0,1e-6,0,0,0]],
                          feedback_iterations=1, passive_tolerance_K=1e-14)
        with self.assertRaisesRegex(ValueError,"sample 0.*converged"):
            run(self.study,"ensemble")

    def test_domain(self):
        for patch in (dict(occurrence=0),dict(point=2),dict(transition="jump")):
            query = dict(self.study["contact_events"][0],**patch)
            with self.assertRaisesRegex(ValueError,"contact_events"):
                run(dict(self.study,contact_events=[query]),"ensemble")
