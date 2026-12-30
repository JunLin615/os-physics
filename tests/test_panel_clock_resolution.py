from contextlib import redirect_stdout, redirect_stderr
from io import StringIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from benchmarks.panel_contact_clock import main


class ClockResolution(unittest.TestCase):
    def test_fixed_data_across_refinements(self):
        obs = dict(switch=10., short=10., cooling=10., final=10.)
        with TemporaryDirectory() as directory:
            path = Path(directory)/"record.json"
            path.write_text(json.dumps(dict(observations_K=obs, allowance_K=.00025)), encoding="utf8")
            for options in (["--modes", "4", "2"],
                            ["--q2", "1", "2", "4", "--wire-cells", "6"]):
                with redirect_stdout(StringIO()) as out:
                    main([str(path), *options])
                data = json.loads(out.getvalue())
                self.assertEqual(data["observations_K"], obs)
                self.assertIn("skipped", data)
                fit = data["fits"][0]
                if options[0] == "--modes":
                    self.assertEqual((fit["ny"], fit["nz"]), (4, 2))
                    self.assertNotIn("q2", fit)
                else:
                    self.assertEqual(fit["q2"], [1, 2, 4])
                    self.assertEqual(fit["cells"], 6)
            for options in (["--modes", "1", "1"], ["--wire-cells", "6"],
                            ["--modes", "3", "2", "--q2", "1", "2", "4"]):
                with self.assertRaises(SystemExit), redirect_stderr(StringIO()):
                    main([str(path), *options])
