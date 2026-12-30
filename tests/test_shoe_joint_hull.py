from fractions import Fraction as Q
import unittest

from benchmarks.shoe_joint_hull import classify, controls, time_slice


class JointHull(unittest.TestCase):
    def test_fixed_and_linear(self):
        vertices = controls([[1, 0, 0]], [(1, 2)], (0, 1))
        self.assertEqual(time_slice(vertices, (1, 2)), (0, 1))
        self.assertIsNone(time_slice(vertices, (1, 2+Q(1, 2**70))))
        line = controls([[1, -1, 0], [0, 1, 0]], [(0, 1), (1, 0)], (.25, .75))
        self.assertEqual(time_slice(line, (Q(3, 8), Q(5, 8))), (Q(1, 4),)*2)
        self.assertIsNone(time_slice(line, (.5, .4)))

    def test_two_atoms(self):
        # y=t/(1+t), z=t²/(1+t). One quarter at 0 and three quarters at 1.
        hull = controls([[1, 0, -1], [0, 1, 0], [0, 0, 1]],
                        [(0, 0), (1, 0), (0, 1)], (0, 1))
        self.assertEqual(time_slice(hull, (Q(3, 8), Q(3, 8))), (Q(3, 4),)*2)

    def test_triangle(self):
        hull = [(Q(0), Q(0), Q(0)), (Q(1), Q(1), Q(0)),
                (Q(0), Q(0), Q(1)), (Q(1), Q(0), Q(0))]
        self.assertEqual(time_slice(hull, (.25, .25)), (.25, .75))

    def test_classification(self):
        row = dict(nodes=[0, 1], fraction=[0., 1.])
        pulse = dict(bary=[[1, -1, 0], [0, 1, 0]], platen_yz_m=[.005, 0.],
                     offset_s=.25, step_s=1., direction=dict(time=[0., 1.]))
        self.assertEqual(classify(row, pulse), "outside_offset")
        self.assertEqual(classify(row, dict(pulse, offset_s=.5)), "unresolved")
        self.assertEqual(classify(row, dict(pulse, direction=dict(time=[0., .25]))),
                         "outside_direction")

    def test_cubic_moments(self):
        from benchmarks.shoe_joint_hull import _controls, _moments, excluded
        # D=1+t², Ny=t, Nz=t². A unit atom at 1/2 has mass 4/5 after dividing by D.
        columns = _controls([[1, -1, 0], [0, 1, 0], [0, 0, 1]],
                            [(0, 0), (1, 0), (0, 1)], (0, 1))
        atom, impossible = _moments(columns, [(Q(1, 2), Q(2, 5), Q(1, 5), Q(1)),
                                               (Q(1, 3), Q(1, 3), Q(), Q(1))])
        self.assertEqual(atom, (Q(4, 5), Q(2, 5), Q(1, 5), Q(1, 10)))
        self.assertFalse(excluded([atom]))
        self.assertTrue(excluded([impossible]))
        self.assertFalse(excluded([atom, impossible]))

    def test_time_rounding(self):
        from benchmarks.shoe_joint_hull import moment_checks
        row = dict(nodes=[0, 1], fraction=[0., 1.])
        t = Q(1, 3)
        pulse = dict(bary=[[1, -1, 0], [0, 1, 0]], platen_yz_m=[.005, 0.],
                     offset_s=float(t), step_s=1., direction=dict(time=[t, t]))
        self.assertEqual(moment_checks(row, pulse), ("time", "rank_deficient"))
