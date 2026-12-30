from fractions import Fraction as Q
import unittest

from benchmarks.shoe_joint_moment import audit, changes, chord, project


class JointMoment(unittest.TestCase):
    def test_following_the_material_point(self):
        # y(x) = x. Independent extremes lose the cancellation.
        line = chord([[1, -1, 0], [0, 1, 0]], [0, 1], [.25, .75])
        self.assertEqual(project(line, (Q(1, 4), Q(3, 4)), [0, 1]), (0, 0, -.5, .5))

    def test_curved_chart(self):
        # y(x) = x^2 / (1+x), with atoms at 1/3 and 1 of weights 3:1.
        line = chord([[1, 1, -1], [0, 0, 1]], [0, 1], [0, 1])
        self.assertEqual(line[:2], (0, .5))
        self.assertEqual(line[3], 0)
        for velocity in (-1, 0, 1):
            low, high, a, b = project(line, (0, velocity), [.5, .5])
            exact = Q(3, 4)*Q(1, 12)+Q(1, 4)*Q(1, 2)-Q(velocity, 2)
            self.assertLessEqual(low, exact)
            self.assertLessEqual(exact, high)
            self.assertEqual((low, high), (a, b))

    def test_reentry_history(self):
        from os_physics.contact_trace import trace
        # Return at t=1/2. The restored tangential stress adds 1/32 m
        # to sticking travel. Relative material y = (t-1)/4.
        yz = [[0, 0], [1, 0], [0, 1], [1, 1]]
        plate = [[[0, y+s, z] for y, z in yz] for s in (0, .25, 0)]
        for rule, slip in (("reset", Q(3, 32)), ("carried", Q(2, 32))):
            result = trace(yz, [[0, 1, 3], [0, 3, 2]], plate, [[1, .125, .5]]*3,
                           [.125, .5], 1., 8., .25, reentry=rule, last_bins=4,
                           projected=True, allocation_pieces=True, work_moments=True,
                           chord_inputs=True)
            work = moment = Q()
            for row in result["allocation_pieces"]:
                offsets = [yz[j][0]-.125 for j in row["nodes"]]
                line = chord(row["bary"], offsets, row["fraction"])
                times = [Q(t)/4 for t in row["fraction"]]
                bounds = project(line, times, row["mean"]["direction_bound"]["time"])
                self.assertEqual(bounds[:2], (-.25, -.25))
                work += Q(row["work_J_m2"])
                moment += Q(row["work_J_m2"])*bounds[0]
            self.assertEqual(work, slip/4)
            self.assertEqual(moment, -slip/16)

    def test_reject_invalid(self):
        with self.assertRaises(ValueError):
            chord([[1, -4, 4]], [1], [0, 1])
        with self.assertRaises(ValueError):
            project((0, 1, 0, 0), (0, 0), [.5, .4])

    def test_work_and_centroid(self):
        k = (1, (.5, 0))
        before = {k: list(map(Q, [1, 1, 2, 0])), (0, (0, 0)): list(map(Q, [1, 0, 1, 0]))}
        after = {k: list(map(Q, [2, 4, 8, 0]))}
        parts = changes(before, after, 1)
        self.assertEqual(parts["work_J_m"], 1)
        self.assertEqual(parts["centroid_J_m"], 1.5)
        self.assertEqual(parts["unmatched_J_m"], -1)
        self.assertEqual(parts["total_J_m"], 1.5)
        self.assertEqual(changes(after, before, 1)["total_J_m"], -1.5)

    def test_report_keeps_outside_piece(self):
        row = dict(piece=7, shoe_J=1., platen_J=1., nodes=[0, 1], shoe_yz_m=[0, 0],
                   fraction=[0., 1.], source_bin=1)
        pulse = dict(step=1, steps=4, step_s=1., offset_s=0., platen_yz_m=[.005, 0.],
                     direction=dict(time=[0., 1.]), bary=[[1, -1, 0], [0, 1, 0]])
        result = audit([row], [pulse], Q(.01))
        self.assertEqual(result["joint_J_m"], [-.02, -.02])
        self.assertEqual(result["representative_J_m"], -.01)
        self.assertEqual(result["outside"], [7])
