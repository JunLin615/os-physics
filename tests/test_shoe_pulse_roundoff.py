from fractions import Fraction as Q
import unittest

from benchmarks.shoe_pulse_roundoff import classify, ledger


class PulseRoundoff(unittest.TestCase):
    def setUp(self):
        self.row = dict(fraction=[0., 1.], nodes=[0, 1, 2])
        # At s=.5 the rational point is (.4,.2) times the node spacing.
        self.pulse = dict(step_s=.1, offset_s=.05, platen_yz_m=[.004, .002],
                          direction=dict(centre=[.4, .4, .2], radius=[0., 0., 0.],
                                         time=[.5, .5]),
                          bary=[[1, -1, 0], [0, 1, 0], [0, 0, 1]])

    def test_atom(self):
        entries = ledger(self.row, self.pulse, False)
        self.assertEqual(classify(self.row, self.pulse, entries, True), "unresolved")

    def test_box(self):
        self.pulse["direction"].update(centre=[.3, .5, .2], radius=[.11, .11, 0.])
        self.pulse["platen_yz_m"][0] = .005
        entries = ledger(self.row, self.pulse, False)
        self.assertEqual(classify(self.row, self.pulse, entries, False), "moment")
        self.assertEqual(classify(self.row, self.pulse, entries, True), "unresolved")

    def test_midpoint(self):
        self.pulse["direction"]["time"] = [.6, .7]
        entries = ledger(self.row, self.pulse, True)
        self.assertEqual(classify(self.row, self.pulse, entries, True), "time")
        with self.assertRaises(ValueError):
            ledger(self.row, self.pulse, False)

    def test_time_and_clipping(self):
        self.row["fraction"] = [.1, .7]
        self.pulse["direction"].update(time=[.3, .6], centre=[1., -.2, .2])
        self.pulse["offset_s"] = .1*(.1+(.7-.1)*((.3+.6)/2))
        time, y, z = ledger(self.row, self.pulse, False)
        self.assertEqual(y[0]["clip"], Q(.01)*Q(.2))
        self.assertLess(z[0]["normalize"], 0)
        exact = Q(.1)*(Q(.1)+(Q(.7)-Q(.1))*(Q(.3)+Q(.6))/2)
        self.assertEqual(sum(time[0].values()), Q(self.pulse["offset_s"])-exact)
        self.assertNotEqual(time[0]["time_sum"], 0)
