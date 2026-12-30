import json
from pathlib import Path
import unittest

from os_physics.transfer import solve
from os_physics.workflow import solve as workflow


def sample(**changes):
    data = dict(frame="bench", mesh_frame="bench", source="synthetic", operation="surface",
                nodes_m=[[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, -1]],
                triangles=[[0, 1, 2]], tetrahedra=[[0, 1, 2, 3], [0, 2, 1, 4]],
                points_m=[[.25, .25, 0], [2, 2, 0]], cell_stress_Pa=[[1, 2, 3, 4, 5, 6],
                                                                      [7, 8, 3, 9, 5, 6]])
    return solve(**dict(data, **changes))


class CellStress(unittest.TestCase):
    def test_interface(self):
        for tri in [[0, 1, 2], [2, 1, 0]]:
            result = sample(triangles=[tri])
            self.assertEqual(result["uncovered_indices"], [1])
            hit, = result["cell_samples"]
            self.assertEqual(hit["point_index"], 0)
            first, second = hit["adjacent"]
            self.assertEqual(first["mean_stress_times_normal_Pa"], [-6, -5, -3])
            self.assertEqual(second["mean_stress_times_normal_Pa"], [6, 5, 3])
            self.assertEqual(second["mean_stress_Pa"][0], 7)

    def test_all_incident_faces(self):
        result = sample(triangles=[[0, 1, 2], [0, 1, 3]], points_m=[[.2, 0, 0]])
        self.assertEqual(result["multiple_indices"], [0])
        a, b = result["cell_samples"]
        self.assertEqual([a["triangle_index"], b["triangle_index"]], [0, 1])
        self.assertEqual(b["adjacent"][0]["mean_stress_times_normal_Pa"], [-4, -2, -5])
        self.assertEqual(sample(points_m=[[2, 2, 2]])["cell_samples"], [])

    def test_wrong_owner_or_field(self):
        for args in (dict(cell_stress_Pa=None), dict(cell_stress_Pa=[[0]*6]),
                     dict(triangles=[[1, 3, 4]]), dict(tetrahedra=[[0, 1, 2, 3]]*2)):
            with self.assertRaises(ValueError):
                sample(**args)

    def test_thermal_constraint(self):
        job = json.loads(Path("studies/assembly_workflow.json").read_text())
        job["inputs"]["part"]["structure"]["fixed"] = list(range(12))
        # Fully clamped linear tetrahedron under a linear temperature gradient.
        steps = workflow(**job)["steps"]
        fields = steps["half"]["fields"]
        rise = sum(fields["temperature_K"])/4-300
        pressure = 7e10*2e-5*rise/(1-2*.25)
        hit = steps["surface"]["fields"]["cell_samples"][0]["adjacent"][0]
        self.assertAlmostEqual(hit["mean_stress_times_normal_Pa"][2]/pressure, 1)
