import unittest

import numpy as np

from os_physics import examples, import_contact


def device(surface, coefficient, **extra):
    return dict(a=["hot", surface], b=["cold", surface], axis=[0, 1, 0],
                damping_N_s_m=coefficient, **extra)


class Dashpots(unittest.TestCase):
    def test_replay_with_equivalent_loads(self):
        job = examples.load("analysis/mount_modes")
        pulse = job["vibration"]["transient"]
        axis = np.array([.6, .8, 0.])
        pulse["dashpots"] = [dict(device("mount", 50), axis=axis.tolist())]
        result = import_contact.solve(**job)["vibration"]
        self.assertGreater(result["dashpot_loss_J"][0], 0.)
        del pulse["dashpots"]
        # Replace the element by opposing resultants reconstructed directly
        # from the two P1 faces. Both use the 1-to-7 diagonal in local IDs.
        weights = np.array([2., 1., 1., 2.])/6
        for sample, loads in zip(result["transient"], pulse["loads"], strict=True):
            v = np.asarray(sample["relative_velocity_m_s"])
            speed = weights @ (v[:8:2]-v[8::2]) @ axis
            self.assertAlmostEqual(-50*speed, sample["dashpot_force_on_a_N"][0])
            loads.extend([dict(face=["hot", "mount"], force_N=(-50*speed*axis).tolist()),
                          dict(face=["cold", "mount"], force_N=(50*speed*axis).tolist())])
        replay = import_contact.solve(**job)["vibration"]
        for a, b in zip(result["transient"], replay["transient"], strict=True):
            np.testing.assert_allclose(a["relative_m"], b["relative_m"], atol=1e-16, rtol=0)
            self.assertEqual(a["state"], b["state"])

    def test_accepted_work(self):
        job = examples.load("analysis/mount_supports")
        pulse = job["vibration"]["transient"]
        pulse.update(event_step_s=1e-7, dashpots=[
            device("mount", 10, heat_fractions=[.2, .5]),
            device("joint", 40, heat_fractions=[.5, .5])])
        pulse["heat"]["damping_fraction"] = .8
        result = import_contact.solve(**job)["vibration"]
        rows = result["transient"]
        self.assertGreater(len(rows), 10)
        # Opposing prescribed triangular accelerations each integrate to .3 m/s.
        self.assertAlmostEqual(rows[-1]["dashpot_force_on_a_N"][0], -6.)
        total = np.zeros(2)
        for left, right in zip(rows, rows[1:]):
            force = .5*np.add(left["dashpot_force_on_a_N"], right["dashpot_force_on_a_N"])
            du = np.subtract(right["relative_m"], left["relative_m"])
            weights = np.array([2., 1., 1., 2.])/6
            travel = weights @ (du[:8, 1]-du[8:, 1]).reshape(4, 2)
            loss = -force*travel
            np.testing.assert_allclose(right["dashpot_loss_J"], loss, atol=1e-18)
            total += loss
            nodal = np.array(right["heat"]["dashpot_nodal_J"]).reshape(2, 4, 2)
            expected = [[.2, .5], [.5, .5]]*loss
            np.testing.assert_allclose(nodal.sum(axis=1), expected, atol=1e-18)
            self.assertEqual(right["thermal_time_s"], 3+right["time_s"])
        np.testing.assert_allclose(result["dashpot_loss_J"], total)
        q = result["pulse_heat"]
        np.testing.assert_allclose(q["dashpot_J"], [.7, 1]*total)
        self.assertAlmostEqual(q["input_J"], 20e-6+q["friction_J"]+q["damping_J"]
                               +sum(q["dashpot_J"]), places=15)
        self.assertAlmostEqual(q["stored_J"], q["input_J"], places=12)

    def test_invalid(self):
        job = examples.load("analysis/mount_supports")
        pulse = job["vibration"]["transient"]
        for d in [device("mount", -1), dict(device("mount", 1), axis=[1,1,0]),
                  device("mount", 1, heat_fractions=[.1, 1.]),
                  dict(device("mount", 1), b=["hot", "mount"])]:
            pulse["dashpots"] = [d]
            with self.assertRaisesRegex(ValueError, "dashpot"):
                import_contact.solve(**job)
        del pulse["heat"]
        pulse["dashpots"] = [device("joint", 10, heat_fractions=[.1, .1])]
        with self.assertRaisesRegex(ValueError, "pulse heat"):
            import_contact.solve(**job)
