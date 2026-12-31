import json
import math
import unittest

from os_physics import examples,hot_etalon


class Iterations(unittest.TestCase):
    def test_resumed(self):
        for name in ("hot_etalon","hot_backing"):
            job = examples.load("analysis/"+name)
            expected = hot_etalon.solve(**job)
            token = None
            rows,energy = [],[]
            total = 0
            while True:
                page = hot_etalon.advance(job,budget=2,checkpoint=token)
                self.assertEqual(page["start"],len(rows))
                rows.extend(page["steps"])
                total += page["used"]
                energy.append(page["absorbed_J"])
                if page["complete"]:
                    break
                self.assertEqual(page["used"],2)
                self.assertNotIn("final_unit_response",page)
                token = json.loads(json.dumps(page["checkpoint"]))
            self.assertEqual(total,sum(r["iterations"] for r in rows))
            self.assertEqual(rows,expected["steps"])
            self.assertEqual(page["final_unit_response"],expected["final_unit_response"])
            self.assertAlmostEqual(math.fsum(energy),expected["absorbed_J"],places=17)

    def test_budget_and_identity(self):
        job = examples.load("analysis/hot_etalon")
        job.update(max_iterations=2,relaxation=.01)
        first = hot_etalon.advance(job,budget=1)
        self.assertEqual(first["temperature_K"],job["network"]["initial_K"])
        self.assertEqual(first["steps"],[])
        token = first["checkpoint"]
        with self.assertRaisesRegex(ValueError,"unresolved"):
            hot_etalon.advance(job,budget=1,checkpoint=token)
        with self.assertRaisesRegex(ValueError,"changed"):
            hot_etalon.advance(dict(job,max_iterations=20),budget=1,checkpoint=token)
        token["state"]["trial_K"][0] += 1
        with self.assertRaisesRegex(ValueError,"changed"):
            hot_etalon.advance(job,budget=1,checkpoint=token)

    def test_inner(self):
        for lateral,cavity in ((False,True),(True,False),(True,True)):
            case = examples.load("analysis/hot_backing")
            if lateral:
                case["spatial"]["lateral"] = dict(padding=2,tolerance=1e-9,max_rounds=100,slices=2)
            if not cavity:
                del case["spatial"]["cavity"]
            else:
                case["spatial"]["cavity"].update(amplitude=.1,tolerance=1e-8)
            expected = hot_etalon.solve(**case)
            token = None
            rows = []
            for _ in range(500):
                page = hot_etalon.advance(case,budget=7,rounds=True,checkpoint=token)
                rows.extend(page["steps"])
                if page["complete"]:
                    break
                self.assertEqual(page["used"],7)
                token = json.loads(json.dumps(page["checkpoint"],allow_nan=False))
                with self.assertRaisesRegex(ValueError,"changed"):
                    hot_etalon.advance(case,budget=1,checkpoint=token)
            self.assertIsNotNone(token)
            self.assertEqual(rows,expected["steps"])
            self.assertEqual(page["final_unit_response"],expected["final_unit_response"])
