import json
import unittest

import numpy as np

from os_physics import sealed_tank


def tank(*lines):
    return dict(times_s=[0, 1], area_m2=.01, level_m=.1, roof_m=.2, density_kg_m3=1000,
                capacity_J_m3K=4e6, gravity_m_s2=10, gas_K=300, gas_Pa=100000, gamma=1.4,
                liquid_K=300, wall_K=300, wall_J_K=100, source="synthetic", lines=list(lines))


class SealedTank(unittest.TestCase):
    def test_adiabatic(self):
        # Compress the original litre of gas to 0.8 L in one second.
        q = 2e-4
        target = 100000*1.25**1.4
        head = target+1200+1e8*q+1e10*q*q
        case = tank(dict(pressure_Pa=head, temperature_K=300, resistance_Pa_s_m3=1e8,
                         quadratic_Pa_s2_m6=1e10))
        r = sealed_tank.solve(**case)["steps"][0]
        self.assertAlmostEqual(r["gas_Pa"], target)
        self.assertAlmostEqual(r["level_m"], .12)
        self.assertAlmostEqual(r["gas_K"], 300*1.25**.4)
        self.assertAlmostEqual(r["gas_work_in_J"], (.0008*target-100)/.4)
        self.assertAlmostEqual(r["liquid_K"], 300.)
        self.assertAlmostEqual(r["imbalance_J"], 0.)

    def test_balanced_exchange(self):
        # 0.1 L out, 0.1 L at 311 K in. Mixed outflow leaves at 301 K.
        case = tank(*(dict(pressure_Pa=p, temperature_K=t, resistance_Pa_s_m3=1e8)
                      for p, t in ((111000, 311), (91000, 280))))
        row = sealed_tank.solve(**case)["steps"][0]
        self.assertAlmostEqual(row["liquid_K"], 301.)
        self.assertAlmostEqual(row["advected_J"], 4000.)
        self.assertAlmostEqual(row["gas_work_in_J"], 0.)
        np.testing.assert_allclose(row["flow_m3_s"], [1e-4, -1e-4])

    def test_fixed_level_heating(self):
        # Supply exactly the predicted final bottom pressure so no liquid
        # flows. Wall rises 2 K, gas rises 1 K, leaking 1 W to liquid.
        capacity = 100/.4/300
        job = tank(dict(pressure_Pa=100000*301/300+1000, temperature_K=300,
                        resistance_Pa_s_m3=1e8))
        job.update(gas_wall_W_K=capacity+1, gas_liquid_W_K=1/(1-1/4000),
                   wall_power_W=200+capacity+1)
        row = sealed_tank.solve(**job)["steps"][0]
        self.assertAlmostEqual(row["level_m"], .1)
        closed = sealed_tank.solve(**dict(job, lines=[]))["steps"][0]
        self.assertAlmostEqual(closed["gas_Pa"], 100000*301/300)
        self.assertAlmostEqual(closed["gas_to_liquid_J"], 1.)
        self.assertAlmostEqual(row["gas_K"], 301.)
        self.assertAlmostEqual(row["wall_K"], 302.)
        self.assertAlmostEqual(row["liquid_K"], 300.00025)

    def test_reversal(self):
        result = sealed_tank.solve(**sealed_tank.example())
        json.dumps(result, allow_nan=False)
        prev = 0.
        for row, pressure, dt in zip(result["steps"], (120000, 90000, 101000), (1, 1, 2)):
            q = row["flow_m3_s"][0]
            self.assertAlmostEqual(pressure-row["bottom_Pa"], 1e8*q+1e7*(q-prev)/dt)
            self.assertAlmostEqual(row["gas_Pa"]*row["headspace_m3"], row["gas_K"]/3)
            self.assertAlmostEqual(row["imbalance_J"], 0., places=8)
            self.assertAlmostEqual(row["pressure_error_Pa"], 0., places=8)
            prev = q
        self.assertLess(result["steps"][1]["flow_m3_s"][0], 0.)

    def test_empty(self):
        job = tank(dict(pressure_Pa=10000, temperature_K=300, resistance_Pa_s_m3=1e5))
        with self.assertRaisesRegex(ValueError, "depleted|empty"):
            sealed_tank.solve(**job)
        with self.assertRaisesRegex(ValueError, "positive"):
            sealed_tank.solve(**dict(job, gas_Pa=0.))

    def test_step_refinement(self):
        # Continuous gas first law dU/dt = p*q + heat. No line inertia.
        from scipy.integrate import solve_ivp
        cv = 100/.4/300

        def rhs(_, state):
            volume, gas, fluid, wall = state
            pressure = (gas/3)/(.002-volume)
            q = (120000-pressure-1e6*volume)/1e8
            return [q, (pressure*q+.1*(fluid-gas)+.2*(wall-gas))/cv,
                    (4e6*max(q, 0)*(305-fluid)+.1*(gas-fluid)+wall-fluid)/(4e6*volume),
                    (10+2*(295-wall)+.2*(gas-wall)+fluid-wall)/100]

        ref = solve_ivp(rhs, [0, 1], [.001, 300, 300, 301], atol=1e-13, rtol=1e-12)
        self.assertTrue(ref.success)
        errors = []
        for n in (8, 16, 32, 64):
            case = sealed_tank.example()
            case.update(times_s=np.linspace(0, 1, n+1).tolist(), wall_power_W=10)
            case["lines"][0].update(pressure_Pa=120000, inertance_Pa_s2_m3=0.)
            row = sealed_tank.solve(**case)["steps"][-1]
            errors.append(abs(row["gas_K"]-ref.y[1,-1]))
        self.assertLess(errors[-1], errors[0]/6)
        self.assertLess(errors[-1], .1)
