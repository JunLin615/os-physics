import itertools
import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics.fin_impedance import _geometry, _impedance, _wire


def example():
    return json.loads((Path(__file__).parents[1]/"examples/fin_phasor_range.json").read_text())


def matrix(r):
    return np.array(r["real_K_W"])+1j*np.array(r["imag_K_W"])


class ThermalBox(unittest.TestCase):
    def test_port_balance_overlap(self):
        a = example()
        a["probes"][1]["span_m"] = [.007,.012]
        a["probes"][0]["lead_side_W_K"] = .0001
        geom = _geometry(**{k:v for k,v in a.items() if k not in
                            ("kind","metadata","frequency_Hz","probe_ranges")})
        for s in (0.,.01j,1j):
            z, losses = _impedance(s,*geom,report=True)
            total = sum(losses)
            for i,wire in enumerate(geom[5]):
                total += _wire(s,*wire).real*abs(z[i+2])**2
            np.testing.assert_allclose(total,z.diagonal().real,rtol=1e-12)

    def test_vertices(self):
        a = example()
        a["probes"][0]["lead_side_W_K"] = .0001
        a["probe_ranges"][0]["lead_side_W_K"] = [.00008,.00015]
        a["probe_ranges"][1]["contact_W_K"] = [.009,.012]
        result = solve(a)
        limits = [(i,k,v) for i,r in enumerate(a.pop("probe_ranges")) for k,v in r.items()]
        for bits in itertools.product((0,1),repeat=len(limits)):
            for b,(i,k,v) in zip(bits,limits):
                a["probes"][i][k] = v[b]
            self.assertTrue(np.all(abs(matrix(solve(a))-matrix(result))<=result["radius_K_W"]))

    def test_dc_storage(self):
        a = example()
        a["probe_ranges"] = [{"capacity_J_K":[.001,.01]},{}]
        result = solve(a)
        self.assertEqual(np.max(result["radius_K_W"][0]), 0.)
        self.assertGreater(result["radius_K_W"][1][3][0], 0.)
        self.assertLess(solve(example())["radius_K_W"][2][3][0], .0021)

    def test_invalid(self):
        for r in ([{}], [{"span_m":[0.,.01]},{}], [{"lead_W_K":[.01,.02]},{}],
                  [{"capacity_J_K":[0.,.005]},{}]):
            with self.assertRaises(ValueError):
                solve(dict(example(),probe_ranges=r))
