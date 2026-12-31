import unittest
import numpy as np

from os_physics.stage_return import solve
from test_stage_reaction import job


def state():
    case = job(1)
    motion = case["stage"]["motion"]
    motion.update(times_s=[0., 2e-5],
                  controller=dict(period_s=2e-5, delay_steps=1, extra_delay_s=1e-5),
                  thermal=dict(initial_K=300., capacity_J_K=.1))
    motion["initial"].update(commands_N=[[1.],[2.]],held_N=[.5])
    case["bridge"] = dict(weights=[.25]*4, conductance_W_K=10.)
    return dict(job=case, cycles=1, epsilon=.001, full_scales=dict(
        pose_m_rad=1e-6, velocity_m_rad_s=.001, relative_m=1e-6, velocity_m_s=.001,
        commands_N=1., held_N=1., stored_J=.1, temperature_K=1.))


class State(unittest.TestCase):
    def test_matrix(self):
        result = solve(**state())
        row, = result["samples"]
        self.assertTrue(row["matched_event_history"])
        matrix = np.array(row["transition"])
        self.assertEqual(matrix.shape, (22,22))
        # At one tick the head shifts to held and the tail shifts to head.
        np.testing.assert_allclose(matrix[[-1,-3]], np.eye(22)[[-3,-2]], atol=1e-10)
        self.assertEqual(row["scaled_state"][-1], 1.)
        self.assertEqual(row["scaled_state"][-3], 2.)
        # Uniform differential mode of the insulated thermal system.
        v = np.zeros(22)
        v[14:19] = 1.
        np.testing.assert_allclose(matrix@v, v, atol=1e-8)
        # Two exchanges each with two half-holds and a constant bridge flux.
        factor = (1+10*1e-5*(10+6/100))**-2
        self.assertAlmostEqual(matrix[18,18]-matrix[14,18],factor,8)

    def test_queue_required(self):
        data = state()
        data["job"]["stage"]["motion"]["initial"].pop("commands_N")
        with self.assertRaisesRegex(ValueError, "commands_N"):
            solve(**data)

    def test_winding(self):
        data = state()
        motion = data["job"]["stage"]["motion"]
        motion["initial"].update(stored_J=.2, winding_J=dict(x=.03))
        motion.update(power_W=0.)
        motion["servos"]["x"]["motor"] = dict(
            force_N_A=1., resistance_ohm=2., winding=dict(capacity_J_K=.01, conductance_W_K=.3))
        from os_physics.stage_reaction import coupled
        samples = coupled(**data["job"])["intervals"][0]["stage"]["samples"]
        self.assertEqual(samples[0]["temperature_K"],302.)
        self.assertEqual(samples[0]["servos"]["x"]["winding_K"],303.)
        self.assertLess(abs(samples[-1]["thermal_imbalance_J"]),1e-13)
