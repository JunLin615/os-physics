import json
import unittest

from os_physics import examples, import_contact


class PulseCheckpoint(unittest.TestCase):
    def test_resume_with_geometric_refresh_and_core(self):
        job = examples.load("analysis/mount_supports")
        job["ties"][0].update(core_initial_K=305., capacity_J_K=.5, conductance_W_K=.3)
        job["vibration"]["geometric_stiffness"] = True
        pulse = job["vibration"]["transient"]
        pulse.update(update_geometric=True, event_step_s=1e-6,
                     dashpots=[dict(a=["hot", "joint"], b=["cold", "joint"], axis=[0,1,0],
                                    damping_N_s_m=2., heat_fractions=[.2,.4])])
        pulse["heat"].update(damping_fraction=.5)
        full = import_contact.solve(**job)["vibration"]
        pulse["stop_s"] = 7e-6
        first = import_contact.solve(**job)["vibration"]
        del pulse["stop_s"]
        pulse["resume"] = json.loads(json.dumps(first["checkpoint"]))
        last = import_contact.solve(**job)["vibration"]
        self.assertEqual(first["transient"]+last["transient"][1:], full["transient"])
        self.assertEqual(first["transient"][-1]["stress_Pa"], last["transient"][0]["stress_Pa"])
        for key in ["input_J", "stored_J", "damping_J", "friction_J"]:
            self.assertAlmostEqual(first["pulse_heat"][key]+last["pulse_heat"][key],
                                   full["pulse_heat"][key], places=16)
        self.assertAlmostEqual(first["dashpot_loss_J"][0]+last["dashpot_loss_J"][0],
                               full["dashpot_loss_J"][0], places=16)

    def test_reject_changed_inputs_or_state(self):
        job = examples.load("analysis/mount_supports")
        pulse = job["vibration"]["transient"]
        del pulse["heat"]
        pulse["stop_s"] = 4e-6
        start = import_contact.solve(**job)["vibration"]
        pulse["resume"] = start["checkpoint"]
        pulse["stop_s"] = 8e-6
        middle = import_contact.solve(**job)["vibration"]
        self.assertEqual(middle["transient"][0]["time_s"], 4e-6)
        pulse["mass_per_s"] += 1
        with self.assertRaisesRegex(ValueError, "checkpoint"):
            import_contact.solve(**job)
        pulse["mass_per_s"] -= 1
        pulse["resume"]["state"]["anchors"][0][0] += .001
        with self.assertRaisesRegex(ValueError, "checkpoint"):
            import_contact.solve(**job)
