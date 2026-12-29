import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from os_physics import solve
from os_physics.export import write_vtk


def example(name):
    return json.loads((Path(__file__).resolve().parents[1]/f"examples/{name}.json").read_text())


class Heaters(unittest.TestCase):
    def test_switched(self):
        case = example("heaters")
        r = solve(case)
        # Conductance of each spoke is kL/6. One 0.1 mJ/K lump per vertex.
        k = np.array([[3,-1,-1],[-1,1,0],[-1,0,1]])/60
        rise = np.zeros(3)
        for i,(dt,q) in enumerate(((.01,[.25,.75,0]), (.02,[0,0,.5]))):
            c = .0001/dt
            rise = np.linalg.solve(k+c*np.eye(3), c*rise+q)
            np.testing.assert_allclose(r["history_K"][i+1][:3],300+rise)
            audit = r["intervals"][i]
            self.assertAlmostEqual(audit["source_J"][("primary","side")[i]],.01)
            self.assertAlmostEqual(audit["imbalance_J"],0)
        self.assertEqual(r["applied_power_W"],[0,0,.5,0])
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/"switch.vtk"
            write_vtk(path,case,r)
            block = path.read_text().split("SCALARS nodal_power_W double 1")[1].splitlines()
            self.assertEqual(list(map(float,block[2:6])),r["applied_power_W"])

    def test_same_face(self):
        case = example("thermal_parts")
        t = case["thermal"]
        t["additional_sources"] = dict(second=dict(illuminated="heater",absorption=t["absorption"]))
        r = solve(case)
        self.assertAlmostEqual(r["anchors"]["heater"]["mean_temperature_K"],360)
        self.assertAlmostEqual(sum(r["fields"]["applied_power_W"]),2)
        self.assertEqual(r["fields"]["source_W"],dict(primary=1,second=1))

    def test_fail(self):
        for key,value in (("power_scale",[1]),("power_scale",[-1,1]),("triangles",[[0,1,3]])):
            case = example("heaters")
            case["additional_sources"]["side"][key] = value
            with self.assertRaises(ValueError):
                solve(case)
