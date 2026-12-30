import json
from pathlib import Path
import unittest

import numpy as np
from scipy.integrate import solve_ivp

from os_physics import solve
from os_physics.fin_tones import _filter_disk


def averages(rows, f, tau, amplitude, rate, delay):
    """Integrate a driven first order ODE and its output from a cold start."""
    edges = rate*np.array([row[:2] for row in rows])-delay
    def rhs(t,state):
        drive = (amplitude*np.exp(2j*np.pi*f*t)).real
        return [(drive-state[0])/tau,state[0]]
    solution = solve_ivp(rhs,(float(edges.min())-50*tau,float(edges.max())),[0.,0.],
                         method="DOP853",dense_output=True,atol=1e-13,rtol=1e-11)
    if not solution.success:
        raise ArithmeticError(solution.message)
    for (a,b),row in zip(edges,rows):
        row[2] = float(20+(solution.sol(b)[1]-solution.sol(a)[1])/(b-a))


class Filters(unittest.TestCase):
    def setUp(self):
        self.model = json.loads((Path(__file__).parents[1]/"examples/fin_channels.json").read_text())
        self.cover = self.model["loaded_cover"]
        self.filters = dict(span_s=[1.2]*2,bead_s=[.3]*2,resolution_s=.05)
        self.cover.update(delay_s=[.12]*2,rate_ppm=[20]*2,gain_ratio=[1.02]*2,
                          filters=self.filters)

    def generate(self,times,shifts=(0.,0.)):
        runs = self.model["runs"]
        z = solve(dict(self.cover["rod"],kind="fin_impedance",
                       frequency_Hz=[run["frequency_Hz"] for run in runs]))
        for i,(run,tau) in enumerate(zip(runs,times)):
            def port(k):
                return .0005*complex(z["real_K_W"][i][k][0],z["imag_K_W"][i][k][0])
            gain = 1.02+.04*shifts[i]
            averages(run["span"],run["frequency_Hz"],tau,gain*port(3),1.,0.)
            averages(run["bead"],run["frequency_Hz"],.3-.2*shifts[i],port(2),1.00002,.12)

    def cells(self):
        return solve(self.model)["loaded_cover"]["cells"]

    def test_time_domain(self):
        self.generate([1.2,1.2])
        self.assertEqual(self.cells()[0]["midpoint"],"witness")
        self.cover["rate_ppm"] = [0,0]
        self.assertEqual(self.cells(),[])
        self.cover["rate_ppm"] = [20,20]
        del self.cover["filters"]
        self.assertEqual(self.cells(),[])

    def test_incompatible_filters(self):
        self.generate([.4,1.6])
        runs = self.model["runs"]
        for run,tau in zip(runs,[.4,1.6]):
            self.model["runs"] = [run]
            self.filters["span_s"] = [tau,tau]
            self.assertEqual(self.cells()[0]["midpoint"],"witness")
        self.model["runs"] = runs
        self.filters["span_s"] = [0,2]
        self.assertEqual(self.cells(),[])

    def test_combined_cover(self):
        self.generate([1.2,1.2])
        self.filters.update(span_s=[1.15,1.3],bead_s=[.26,.34])
        self.cover.update(rate_ppm=[10,30],gain_ratio=[1.015,1.025])
        self.cover["rod"]["probe_ranges"] = [dict(lead_W_K=[.000999,.001001]),{}]
        self.cover["material_resolution"] = .01
        def contains(cell):
            limits = cell["filters"]
            return all(a<=x<=b for (a,b),x in
                       ((limits["span_s"],1.2),(limits["bead_s"],.3),
                        (cell["rate_ppm"],20),(cell["gain_ratio"],1.02)))
        self.assertTrue(any(map(contains,self.cells())))

    def test_disk(self):
        for f in [.01,.02,10.]:
            z,r = _filter_disk(f,[1.,.4],[1.,.3],0.)
            for a in (0,1,2):
                for b in (.1,.4,.7):
                    s = 2j*np.pi*f
                    self.assertLessEqual(abs((1+s*b)/(1+s*a)-z),r)

    def test_invalid(self):
        for change in (dict(span_s=[-1,2]),dict(bead_s=[1,.9]),dict(resolution_s=0)):
            self.cover["filters"] = dict(self.filters,**change)
            with self.assertRaises(ValueError):
                self.cells()

    def drift(self, amounts):
        progress = [.5,1.]
        self.filters["drift"] = dict(progress=progress,changes=[.04,.6,-.2],
                                     amount=[-1,1],resolution=.125)
        shifts = [u*d for u,d in zip(progress,amounts)]
        self.generate([1.2+.6*s for s in shifts],shifts)
        return self.filters["drift"]

    def test_drift_with_loading(self):
        drift = self.drift([.75,.75])
        drift["amount"] = [.75]*2
        self.assertEqual(self.cells()[0]["midpoint"],"witness")
        drift["amount"] = [0,0]
        self.assertEqual(self.cells(),[])
        drift["amount"] = [-1,1]
        rod = self.cover["rod"]
        c = rod["capacity_J_m_K"]
        rod["rod_ranges"] = dict(capacity_J_m_K=[.999*c,1.001*c])
        rod["probe_ranges"] = [dict(lead_W_K=[.000999,.001001]),{}]
        self.cover["material_resolution"] = .0011
        def contains(cell):
            return all(a<=x<=b for (a,b),x in
                       ((cell["filters"]["amount"],.75),
                        (cell["rod_ranges"]["capacity_J_m_K"],c),
                        (cell["probe_ranges"][0]["lead_W_K"],.001)))
        self.assertTrue(any(map(contains,self.cells())))

    def test_incompatible_drift(self):
        amounts = [.75,-.75]
        drift = self.drift(amounts)
        self.assertEqual(self.cells(),[])
        for run,u,d in zip(self.model["runs"],drift["progress"],amounts):
            self.model["runs"] = [run]
            drift.update(progress=[u],amount=[d,d])
            self.assertEqual(self.cells()[0]["midpoint"],"witness")

    def test_invalid_drift(self):
        drift = dict(progress=[.5,1.],changes=[0,0,0],amount=[-1,1],resolution=.1)
        for change in (dict(progress=[1]),dict(progress=[-.1,1]),dict(amount=[1,0]),
                       dict(changes=[1.02,0,0]),dict(changes=[0,0,.4]),
                       dict(changes=[0,1]),dict(resolution=0)):
            self.filters["drift"] = dict(drift,**change)
            with self.assertRaises(ValueError):
                self.cells()
