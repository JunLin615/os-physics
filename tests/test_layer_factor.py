import unittest

from benchmarks.layer_factor import compare, stages
from benchmarks.layer_sparse_ledger import snapshot


class FrozenClamp(unittest.TestCase):
    def test_same_backend(self):
        source = snapshot()
        result = stages(source)
        self.assertEqual(result["u_m"], source["u_m"])
        self.assertEqual(result["difference"]["change_N"], 0)

    def test_load_only(self):
        source = snapshot()
        f = source["force_N"].copy()
        f[source["free"].index(True)] += 1
        change = compare(stages(source), stages(dict(source, force_N=f)))
        for key in ("scale", "scaled_K", "lower", "upper", "rows", "columns"):
            self.assertEqual(change[key]["changed"], 0)
        self.assertEqual(change["scaled_rhs"]["changed"], 1)
        self.assertGreater(change["u_m"]["changed"], 0)
