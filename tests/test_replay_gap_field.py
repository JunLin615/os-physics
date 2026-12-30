import unittest

from benchmarks.replay_gap_field import audit, trace


class GapField(unittest.TestCase):
    def test_midpoint_is_not_coefficient(self):
        # Vertex value -3, midpoint -0.6, Bernstein edge coefficient +1.8.
        structure = dict(displacement_m=[[-5., 0., 0.]]*3,
                         mid_displacement_m=[[-1., 0., 0.]]*3,
                         mid_edges=[[2, 0], [1, 2], [1, 0]])
        row = dict(fields=dict(structure=structure),
                   anchors=dict(right=dict(nodes=[0, 1, 2], triangles=[[2, 1, 0]])))
        result = trace(row, 0.)
        self.assertEqual(result["triangle_bounds_m"], [[-3., 1.8]])
        self.assertEqual(result["unresolved"], 1)

    def test_well_separated_traces(self):
        for offset, key in ((-10000, "positive"), (10000, "nonpositive")):
            row = audit(offset)
            for stage in ("detached", "coupled"):
                self.assertEqual(row[stage][key], 4)
