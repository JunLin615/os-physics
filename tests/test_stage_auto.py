import json
import unittest

from os_physics.stage_reaction import coupled
from test_stage_impact import impact


def automatic():
    case = impact()
    case["auto_impact"] = case["loads"][0].pop("impact")
    del case["auto_impact"]["indices"]
    case["auto_impact"]["gap_tolerance_m"] = 2e-11
    case["event_s"] = 1e-9
    case["mount"]["stops"][0]["gap_m"] = 5e-8
    case["stage"]["motion"]["brake"] = dict(stage="X",point_m=[0,0,.015],
                                             static_N=3.,kinetic_N=1.)
    return case


class Automatic(unittest.TestCase):
    def test_motion(self):
        case = automatic()
        result = coupled(**case)
        rows = result["intervals"]
        row = rows[1]
        self.assertAlmostEqual(row["start_s"],5e-8/(.000875/.06875),8)
        hit = row["impulse"]
        self.assertEqual(hit["indices"],[0])
        self.assertLess(abs(hit["residual_J"]),1e-17)
        self.assertTrue(row["stage"]["samples"][0]["brake"]["sticking"])
        self.assertLess(hit["closing_after_m_s"][0],0)
        self.assertLess(result["pulse"]["steps"][-1]["relative_m"][3][2],5e-8)
        saved = json.loads(json.dumps(coupled(**case,budget=1)["checkpoint"]))
        self.assertEqual(coupled(**case,checkpoint=saved)["intervals"],rows[1:])

    def test_overrun(self):
        case = automatic()
        case["auto_impact"]["gap_tolerance_m"] = 0.
        with self.assertRaisesRegex(ValueError,"overrun"):
            coupled(**case)

    def test_preload(self):
        from test_pulse_faces import blocks
        from os_physics.stage_return import _coordinates
        case = automatic()
        mount = blocks(2,0)
        mount.pop("segments")
        mount["preload"].update(state=["stick"]*3, conductance_W_K=[1.]*3)
        mount["stops"] = [dict(nodes=[1],axis=[0,0,1],gap_m=0.,stiffness_N_m=500.)]
        case["mount"] = mount
        case["auto_impact"]["weights"] = [0,1]+[0]*6
        case["loads"] = [dict(impulse_N_s=[[0]*3,[0,0,.001]]+[[0]*3]*6)]
        scales = _coordinates(case,dict(pose_m_rad=1.,velocity_m_rad_s=1.,relative_m=1.,
                                         velocity_m_s=1.,stored_J=1.,temperature_K=1.))
        self.assertIn("mount/initial/temperature_K/1",scales)
        mount["initial"]["temperature_K"][1] += 1.
        data = coupled(**case)
        jump = data["intervals"][0]["impulse"]
        self.assertGreater(jump["loss_J"],0)
        self.assertLess(abs(jump["residual_J"]),1e-16)
        self.assertIsNone(data["pulse"]["invalid_since_s"])
        self.assertGreater(data["pulse"]["steps"][-1]["temperature_K"][1],300.99)
        self.assertEqual(mount["thermal"]["initial_K"][1],300.)
