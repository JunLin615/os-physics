import unittest

from benchmarks.replay_bulk_swap import exchange


class Swap(unittest.TestCase):
    def test_four_combinations(self):
        a = dict(analysis="solid", nodes=[], cells=[], calls=1, entries=[[0,0,1], [0,1,2]])
        b = dict(a, entries=[[0,0,3], [1,0,4]])
        self.assertEqual(exchange(a,b,"control"), {(0,0):1, (0,1):2})
        self.assertEqual(exchange(a,b,"support"), {(0,0):1, (1,0):4})
        self.assertEqual(exchange(a,b,"shared"), {(0,0):3, (0,1):2})
        self.assertEqual(exchange(a,b,"both"), {(0,0):3, (1,0):4})
        for key in ("analysis", "nodes", "cells", "calls"):
            with self.assertRaisesRegex(ValueError, key):
                exchange(a, dict(b, **{key: None}), "both")
