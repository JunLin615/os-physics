from unittest import TestCase

from benchmarks.stop_crossing import model
from os_physics import solve


class Threshold(TestCase):
    def test_switch(self):
        case = model()
        result = solve(case)
        report = result["fields"]["stop_crossings"]
        self.assertEqual(report,solve(result["case"])["stop_crossings"])
        first = (1e-6+100*(1/5e8+.36/3.5e8))/.24e-6
        events = report["readout"]["crossings"]
        self.assertEqual([e["entering"] for e in events],[True,False])
        for e,exact in zip(events,[first,20-first]):
            a,b = e["bracket_s"]
            self.assertLessEqual(a,exact)
            self.assertGreaterEqual(b,exact)
            self.assertLessEqual(b-a,.001)
            self.assertGreater(abs(e["linear_force_time_s"]-exact),3.)
            x,y = e["bracket_N"]
            self.assertLessEqual((x-100)*(y-100),0.)

    def test_no_switch(self):
        case = model()
        spec = case["thermal"]["stop_crossings"]["readout"]
        spec.update(compression_N=500)
        self.assertEqual(solve(case)["fields"]["stop_crossings"]["readout"]["crossings"],[])
        spec.update(tolerance_s=-1)
        with self.assertRaisesRegex(ValueError,"tolerance_s"):
            solve(case)
        spec.update(stop="left")
        with self.assertRaisesRegex(ValueError,"stop anchor"):
            solve(case)
