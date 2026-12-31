"""Synthetic mixing across three stirred vessels and three pipes."""
import unittest

import numpy as np
from scipy.integrate import solve_ivp

from os_physics import coolant_waves


def circuit():
    return dict(
        junction_m3_Pa=[0.]*3, max_step_s=.001,
        tanks=[dict(capacity_m3=2e-6, liquid_m3=1e-6, gas_Pa=1e5, liquid_K=t,
                    suspended_kg=[m*1e-9, 0.]) for t,m in [(310,5),(290,3),(300,0)]],
        pipes=[dict(ends=ends, cells=1, area_m2=1e-5, length_m=.1,
                    speed_m_s=1000., density_kg_m3=1000.,
                    mixture=dict(cell_kg=[[0.,0.]], gas_R_J_kgK=287., gamma=1.4))
               for ends in [[0,2],[2,1],[2,0]]],
        jacket=dict(nodes=[[0],[1],[2]], max_step_s=.001, initial_K=[300.]*3,
                    power_W=[0.]*3, capacity_J_K=[4.]*3,
                    reference_K=[300.]*3, log_drag_per_K=[0.]*3),
        transport=[dict(cp_J_kgK=4000., collision_m3_kg_s=0., separation_s_inv=[0.,0.],
                        max_step_s=.001, source="synthetic") for _ in range(3)],
        commands=[dict(duration_s=.02, injection_m3_s=[0.]*3,
                       streams=[dict(flow_m3_s=q*1e-6, pump_loss_W=w)
                                for q,w in [(10,2),(-5,0),(12,0)]])])


def continuous():
    # mL, K above 300, micrograms. Independent continuous balances for
    # tank temperatures and concentrations followed by pipe inventories.
    def rhs(t, y):
        v = 1+np.array([2,-5,3])*t
        result = []
        for a,b,c,x,z,w in y.reshape(2,6):
            result.extend([12*(w-a)/v[0], 0., (10*(x-c)+5*(z-c))/v[2],
                           10*(a-x), 5*(b-z), 12*(c-w)])
        result[3] += .5
        return result
    return solve_ivp(rhs,(0,.02),[10,-10,0,0,0,0,5,3,0,0,0,0],
                     method="DOP853",rtol=1e-12,atol=1e-13).y[:,-1]


class Mixing(unittest.TestCase):
    def test_mixing(self):
        ref = continuous()
        volumes = np.array([1.04,.9,1.06])
        errors = []
        for dt in [.002,.001,.00025,.000125]:
            case = circuit()
            case["jacket"]["max_step_s"] = dt
            rows = list(coolant_waves.history(**case))
            windows = [r["jacket"] for r in rows if r["jacket"]]
            end = windows[-1]
            state = end["tanks"]
            gas = np.array(state["suspended_kg"])[:,0]*1e9
            pipes = end["transport"]["lines"]
            carried = [p["mixture"]["cell_kg"][0][0]*1e9 for p in pipes]
            t = np.subtract(state["liquid_K"],300.)
            u = np.subtract(end["temperature_K"],300.)
            actual = np.r_[t,u,gas/volumes,carried]
            errors.append(np.max(abs(actual-ref)))
            self.assertGreater(carried[-1],0.)
            self.assertAlmostEqual(sum(carried)+sum(gas),8.,11)
            self.assertAlmostEqual(4*(t@volumes+sum(u)),.04,9)
            np.testing.assert_allclose(state["gas_Pa"],1e5/(2-volumes)**1.4,rtol=1e-12)
            work = .25*sum((2-volumes)**(-.4)-1)
            self.assertAlmostEqual(sum(w["tanks"]["shaft_J"] for w in windows),work+.04,12)
            for w in windows:
                self.assertLess(abs(w["tanks"]["work_error_J"]),1e-15)
                self.assertLess(abs(w["tanks"]["heat_error_J"]),2e-12)
        self.assertTrue(np.all(np.diff(errors)<0))
        self.assertLess(errors[-1],.002)

    @unittest.expectedFailure
    def test_250us_lag(self):
        # Preserve #2861 at the original resolution and tolerance.
        case = circuit()
        case["jacket"]["max_step_s"] = .00025
        final = list(coolant_waves.history(**case))[-1]["jacket"]["tanks"]
        self.assertLess(abs(final["liquid_K"][0]-300.-continuous()[0]),.002)

    def test_wave_feedback(self):
        case = circuit()
        case["initial_Pa"] = [2.,3.,4.]
        rows = list(coolant_waves.history(**case))
        row = rows[-1]
        budget = row["jacket"]
        volume = np.array([1.04,.9,1.06])
        compliance = 1e-6*(2-volume)**2.4/1.4e5
        for pipe, result in zip(case["pipes"],budget["transport"]["lines"]):
            compliance[pipe["ends"]] += .5*result["compliance_m3_Pa"][0]
        start = 9e-6/1.4e5+9.5e-15
        self.assertAlmostEqual(compliance@row["junction_Pa"]/start,1.,11)
        self.assertLess(max(abs(r["pipes"][0]["impulse_error_N_s"]) for r in rows),1e-20)

    def test_reject(self):
        case = circuit()
        case["commands"][0]["streams"][1]["flow_m3_s"] = -.002
        with self.assertRaisesRegex(ValueError,"emptying"):
            next(coolant_waves.history(**case))
