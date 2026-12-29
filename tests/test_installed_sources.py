from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from benchmarks._installed import compare_sources


class ReplaySources(unittest.TestCase):
    def test_missing_added_and_changed(self):
        with TemporaryDirectory() as tmp:
            a, b = Path(tmp)/"old", Path(tmp)/"new"
            for folder in a, b:
                folder.mkdir()
                (folder/"__init__.py").write_bytes(b"")
                (folder/"sub").mkdir()
            (a/"ignored.txt").write_bytes(b"different")
            compare_sources(a, b)
            file = Path("sub")/"model.py"
            (a/file).write_bytes(b"first")
            for installed, checkout in ((a,b), (b,a)):
                with self.assertRaisesRegex(RuntimeError, "model.py"):
                    compare_sources(installed, checkout)
            (b/file).write_bytes(b"second")
            with self.assertRaisesRegex(RuntimeError, "model.py"):
                compare_sources(a, b)
            (a/file).write_bytes(b"second")
            compare_sources(a, b)
