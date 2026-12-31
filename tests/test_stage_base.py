import unittest
import numpy as np

from os_physics import examples, project, stage_base, solid_pulse
from test_stage_servo import carriage


class StageBase(unittest.TestCase):
    def test_mount(self):
        pulse = project.run(examples.load("workflow/hot_readout"),"workflow")["steps"]["pulse"]["case"]
        with self.assertRaisesRegex(ValueError,"pivot"):
            stage_base.build(stage=carriage(),name="X",mount=pulse)
        del pulse["segments"]
        case = stage_base.build(stage=carriage(),name="X",mount=pulse)
        result = solid_pulse.solve(**case)
        for row in result["steps"][1::2]:
            t = row["time_s"]*4000
            shift = np.subtract(row["inertial_m"],row["relative_m"])
            speed = np.subtract(row["inertial_m_s"],row["velocity_m_s"])
            np.testing.assert_allclose(shift[:,0],6/16e6*(1-(1+t)*np.exp(-t)),atol=1e-15)
            np.testing.assert_allclose(speed[:,0],6/4000*t*np.exp(-t),atol=1e-12)
        self.assertGreater(np.linalg.norm(row["support_N"]),0)
