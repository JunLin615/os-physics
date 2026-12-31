import json
import unittest

from os_physics import examples, project


class InstalledPhysics(unittest.TestCase):
    def test_editable_records(self):
        for name,path,unit in (
                ("coolant_waves","history/0/jacket/tanks/mean/position_m/0","m"),
                ("stage_hot_reference","samples/0/delta_tension_N/0","N"),
                ("pupil_pose","shift_m/2","m")):
            with self.subTest(name=name):
                case = examples.load("analysis/"+name)
                data = project.record(case,source="synthetic",revision="test",analysis=name,
                                      readings={path:dict(unit=unit,absolute=0)})
                self.assertTrue(project.replay(json.loads(json.dumps(data)))["within"])
