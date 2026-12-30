import unittest

from benchmarks.replay_gap_active import audit


class Active(unittest.TestCase):
    def test_history_continuity(self):
        for offset in (-10000, 20, 10000):
            result = audit(offset)
            for name in ("native", "uniform"):
                row = result[name]
                history = row["history"]
                self.assertEqual(len(history), row.get("iterations", 64))
                for a, b in zip(history, history[1:]):
                    self.assertEqual(a["actual"], b["initial"])
                if "unresolved" in row:
                    self.assertIsNone(row["accepted_set_changed"])
                else:
                    final = history[-1]
                    self.assertEqual(final["initial"], final["predicted"])
                    self.assertEqual(row["accepted_set_changed"], final["predicted"] != final["actual"])
