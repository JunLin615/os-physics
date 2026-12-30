import json
from math import cos, sin, pi
from pathlib import Path
import unittest

from scipy.integrate import quad

from os_physics import solve


class CommonClock(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/fin_clock.json").read_text())
        self.params = self.case["clock_cover"]
        self.params.update(rate_ppm=[10.,10.],delay_s=[.0143,.0143])

    def cells(self):
        return solve(self.case)["clock_cover"]["cells"]

    def test_epoch(self):
        self.assertEqual(self.cells()[0]["midpoint"],"witness")
        self.params.update(rate_ppm=[0.,0.])
        self.assertEqual(self.cells(),[])

    def test_distinct_rates(self):
        # Individual runs admit separate clocks. Seek one common clock.
        for row in self.case["runs"][0]["bead"]:
            for j in [0,1]:
                row[j] *= 1.00001/1.0001
        self.params.update(rate_ppm=[10.,100.],resolution_ppm=5.)
        self.assertEqual(self.cells(),[])
        first,second = self.case["runs"]
        for rate,run in ((100.,first),(10.,second)):
            self.params.update(rate_ppm=[rate,rate])
            self.case["runs"] = [run]
            self.assertEqual(self.cells()[0]["midpoint"],"witness")

    def test_edge_scaling(self):
        # Wide clock stretch exposes use of nominal instead of actual duration.
        rate = 1.2
        delay = -.021
        self.params.update(lead_capacity_J_K=0.,rate_ppm=[199990,200010],
                           resolution_ppm=4.,delay_s=[delay,delay])
        self.case["runs"] = self.case["runs"][:1]
        run = self.case["runs"][0]
        w = 2*pi
        for key in ("span","bead"):
            if key=="span":
                signal = lambda t: 25+1.1*cos(w*t)-w*.4*sin(w*t)
            else:
                signal = lambda t: 26+cos(w*(rate*t-delay))
            for row in run[key]:
                a,b = row[:2]
                row[2] = quad(signal,a,b)[0]/(b-a)
        self.assertTrue(any(a<=200000<=b for a,b in (c["rate_ppm"] for c in self.cells())))

    def test_uninformative(self):
        for run in self.case["runs"]:
            run["span"] = [[0.,0.,25.,0.,0.]]*3
        self.assertEqual(self.cells()[0]["midpoint"],"unresolved")

    def test_invalid(self):
        for rates in ([-1e6,0],[1,0]):
            self.params.update(rate_ppm=rates)
            with self.assertRaises(ValueError):
                self.cells()

    def test_contact_segment(self):
        self.params.update(contact_W_K=.00999,
                           material_path=dict(end=dict(contact_W_K=.01001),resolution=1/256))
        boxes = [cell["fraction"] for cell in self.cells()]
        self.assertTrue(any(a<=.5<=b for a,b in boxes))
        self.assertTrue(all(.49<=a<=b<=.51 for a,b in boxes))

    def test_scale_invariance(self):
        end = {k:3*self.params[k] for k in ("contact_W_K","lead_W_K",
                                           "bead_capacity_J_K","lead_capacity_J_K")}
        self.params.update(material_path=dict(end=end,resolution=.25))
        cells = self.cells()
        self.assertEqual(len(cells),4)
        self.assertTrue(all(cell["midpoint"]=="witness" for cell in cells))
        self.params.update(rate_ppm=[0.,0.])
        self.assertEqual(self.cells(),[])

    def test_ladder_envelope(self):
        # Independent finite RC ladder, including distributed side loss.
        from os_physics.fin_tones import _spread
        centre = dict(lead_W_K=.002,contact_W_K=.01,lead_capacity_J_K=.004,
                      bead_capacity_J_K=.002,lead_side_W_K=.001)
        slope = dict(lead_W_K=.001,contact_W_K=-.003,lead_capacity_J_K=.003,
                     bead_capacity_J_K=.001,lead_side_W_K=-.001)
        n = 1024
        for w in (.2,3.,20.):
            def ladder(s):
                p = {k:x+s*slope[k] for k,x in centre.items()}
                r = 1/(n*p["lead_W_K"])
                g = (p["lead_side_W_K"]+1j*w*p["lead_capacity_J_K"])/n
                y = 1/r+g/2
                for _ in range(n-1):
                    y = g/2+1/(r+1/(y+g/2))
                return 1+(y+1j*w*p["bead_capacity_J_K"])/p["contact_W_K"]

            bound = _spread(w,centre,slope,.5,.0085)
            for j in range(-5,6):
                self.assertLess(abs(ladder(j/10)-ladder(0)),bound)

    def test_bad_endpoint(self):
        self.params.update(material_path=dict(end=dict(contact_W_K=0),resolution=.1))
        with self.assertRaises(ValueError):
            self.cells()
