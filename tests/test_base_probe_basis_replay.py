import io
import unittest

import numpy as np

from benchmarks.base_probe_basis_replay import compare
from benchmarks.base_probe_cross_replay import prepare, fingerprint


class EigenReplay(unittest.TestCase):
    def test_modal_projection_after_basis_replay(self):
        report, data = compare(low=2, high=3, count=9)
        self.assertEqual(report["input_sha256"], fingerprint(prepare(2, 3, 9)))
        buffer = io.BytesIO()
        np.savez(buffer, **data)
        buffer.seek(0)
        with np.load(buffer, allow_pickle=False) as saved:
            other, _ = compare(saved, low=2, high=3, count=9)
        self.assertEqual(other, report)
        data["vectors_2"] = data["vectors_2"][:, :-1]
        with self.assertRaises(ValueError):
            compare(data, low=2, high=3, count=9)
