from decimal import Decimal, localcontext
import json
from math import pi
from pathlib import Path
import unittest

import numpy as np
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import spsolve

from benchmarks.fin_304 import CP, K, case, reference, response
from os_physics import solve


class Reference304(unittest.TestCase):
    def test_log_fits(self):
        with localcontext() as ctx:
            ctx.prec = 42
            for t in (4,77,293.15,300):
                x = Decimal(str(t)).log10()
                for table,actual in zip((K,CP),reference(t)):
                    y = sum(Decimal(str(c))*x**j for j,c in enumerate(table))
                    self.assertAlmostEqual(actual/float(Decimal(10)**y),1.,places=10)
        for t in (3.,323.15):
            with self.assertRaises(ValueError):
                reference(t)

    def test_independent_network(self):
        # Cell-centre rod plus uniform lead cells, both 1-D. First bead wired.
        model = case(*reference(293.15))
        data = json.loads((Path(__file__).parents[1]/"examples/fin_channels.json").read_text())
        cover = data["loaded_cover"]
        cover.update(delay_s=[.12]*2,rate_ppm=[20]*2,gain_ratio=[1.02]*2,
                     material_resolution=.02)
        c0 = model["capacity_J_m_K"]
        cover["rod"]["rod_ranges"] = dict(capacity_J_m_K=[.97*c0,1.04*c0])
        cover["rod"]["probe_ranges"] = [dict(lead_capacity_J_K=[.0298,.0302]),{}]
        cells = solve(data)["loaded_cover"]["cells"]
        disks = [cell["transfer_ratio"] for cell in cells
                 if cell["rod_ranges"]["capacity_J_m_K"][0]<=c0<=cell["rod_ranges"]["capacity_J_m_K"][1]]
        self.assertTrue(disks)
        n,m = 1200,200
        dx = .15/n
        ratios = []
        for row in response(model)["tones"]:
            s = 2j*pi*row["frequency_Hz"]
            matrix = lil_matrix((n+2+m,)*2,dtype=complex)
            def link(a,b,g):
                matrix[a,a] += g
                matrix[b,b] += g
                matrix[a,b] -= g
                matrix[b,a] -= g
            for i in range(n):
                matrix[i,i] += dx*(model["side_W_m_K"]+s*model["capacity_J_m_K"])
                if i:
                    link(i,i-1,model["axial_W_m_K"]/dx)
            for j,(start,c) in enumerate(((48,.004),(104,.002))):
                matrix[n+j,n+j] += c*s
                for i in range(start,start+16):
                    link(i,n+j,.01/16)
            for j in range(m):
                i = n+2+j
                matrix[i,i] += s*.03/m
                link(i,i-1 if j else n,m*(.001 if j else .002))
            matrix[-1,-1] += m*.002
            power = np.zeros(matrix.shape[0])
            power[0] = 1.
            t = spsolve(matrix.tocsc(),power)
            z = t[n+1]/t[n]
            self.assertLess(abs(abs(z)-row["loaded_gain"]),2e-5)
            self.assertLess(abs(-np.angle(z)/s.imag-row["loaded_delay_s"]),.001)
            for pair in disks:
                x,y,r = pair[len(ratios)]
                self.assertLess(abs(z-complex(x,y)),r)
            ratios.append(z*np.exp(-s*1.7))
        phase = np.angle(ratios[1]/ratios[0]**2)
        self.assertLess(abs(phase-response(model)["clock_cancelled_rad"]),.0001)

    def test_effective_comparison(self):
        a,b = response(case(*reference(293.15))),response(case(3.74382,502))
        self.assertGreater(b["clock_cancelled_rad"]-a["clock_cancelled_rad"],.30)
