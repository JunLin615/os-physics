import unittest

from benchmarks.shoe_pulse_ledger import ledger


class PulseLedger(unittest.TestCase):
    def setUp(self):
        self.rows = [dict(shoe_yz_m=[0., 0.], piece=i, shoe_J=w, platen_J=0.)
                     for i, w in enumerate([5., 2., 1.])]
        self.local = dict(records=[dict(piece=i, rounded="rank_deficient") for i in range(3)])
        links = [dict(first=0, last=i, status=s) for i, s in enumerate(("start", "stick", "radius"))]
        self.linked = dict(inheritance=dict(records=[dict(shoe_yz_m=[0., 0.], strokes=links)]),
                           records=[dict(piece=i, shoe_yz_m=[0., 0.], rounded=s, link=links[i])
                                    for i, s in enumerate(("unresolved", "time", "chain_radius"))])

    def test_overlapping_prefixes(self):
        result = ledger(self.rows, self.local, self.linked, "rounded")
        self.assertEqual(result["union_J"], [8., 8.])
        self.assertEqual(result["minimum_J"], [2., 2.])
        self.assertEqual(result["minimum_strokes"], 1)
        self.local["records"][2]["rounded"] = "moment"
        result = ledger(self.rows, self.local, self.linked, "rounded")
        self.assertEqual(result["minimum_J"], [3., 3.])
        self.assertEqual(result["minimum_strokes"], 2)

    def test_no_pulse_and_id_mismatch(self):
        self.linked["records"][1]["rounded"] = "unresolved"
        result = ledger(self.rows, self.local, self.linked, "rounded")
        self.assertEqual(result["minimum_J"], [1., 1.])
        for obj in (self.local, self.linked):
            obj["records"].pop()
        result = ledger(self.rows[:-1], self.local, self.linked, "rounded")
        self.assertEqual(result["minimum_J"], [0., 0.])
        self.assertEqual(result["minimum_strokes"], 1)
        self.rows[0]["piece"] = 42
        with self.assertRaises(ValueError):
            ledger(self.rows[:-1], self.local, self.linked, "rounded")
