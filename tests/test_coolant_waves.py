"""Acoustic cooling networks, SI. No measured data."""
import unittest
import numpy as np
from scipy.linalg import expm
from os_physics import coolant_waves as waves


def arrest(cells=100):
    return dict(junction_m3_Pa=[0.,0.],max_step_s=.0004/cells,
                commands=[dict(duration_s=.0004,injection_m3_s=[1e-6,0.])],
                pipes=[dict(ends=[0,1],cells=cells,length_m=1.,area_m2=1e-4,
                            density_kg_m3=1000.,speed_m_s=1000.,initial_m3_s=1e-6)])


class Acoustic(unittest.TestCase):
    def test_arrest(self):
        r = list(waves.history(**arrest()))
        # Before the reflection, pressure just behind the wave is rho*c*u.
        p = np.array(r[-1]["pipes"][0]["pressure_Pa"])
        self.assertAlmostEqual(np.mean(p[-15:])/10000.,1.,delta=.01)
        self.assertLess(abs(p[5]),1.)
        self.assertLess(max(abs(a["energy_error_J"]) for a in r),1e-18)
        self.assertLess(max(abs(a["volume_error_m3"]) for a in r),1e-22)

    def test_air(self):
        # Two single reaches joined by a massless piston, damped gas duct.
        job = arrest(1)
        tank = dict(gas_Pa=1e5,capacity_m3=5e-5,liquid_m3=1e-5)
        cap = waves.tank_compliance(tank,1.4)
        job.update(junction_m3_Pa=[0.,cap,0.],max_step_s=1e-6)
        job["pipes"].append(dict(ends=[1,2],cells=1,length_m=.17,area_m2=1e-5,
                                density_kg_m3=1.2,speed_m_s=340.,resistance_Pa_s_m3=1e7))
        job["commands"][0]["injection_m3_s"] = [0.,0.,0.]
        # Independent continuous five-state equations.
        G = .17e-5/(2*1.2*340**2)
        C = cap+G+5e-14
        A = np.array([[0,0,0,-2e13,0],[0,0,0,1/C,-1/C],[0,0,0,0,1/G],
                      [1e-7,-1e-7,0,0,0],[0,1/20400,-1/20400,0,-1e7/20400]])
        expected = expm(.0004*A)[:,3]*1e-6
        rows = list(waves.history(**job))
        np.testing.assert_allclose(rows[-1]["junction_Pa"],expected[:3],rtol=2e-6)
        self.assertGreater(sum(a["loss_J"] for a in rows),0.)
        for r in rows:
            for pipe in r["pipes"]:
                self.assertAlmostEqual(pipe["impulse_error_N_s"],0.,18)

    def test_invalid(self):
        job = arrest()
        job["pipes"][0]["speed_m_s"] = 0.
        with self.assertRaises(ValueError):
            next(waves.history(**job))
