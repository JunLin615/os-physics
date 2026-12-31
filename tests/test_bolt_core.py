from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from os_physics import bench, field_store, import_contact, posts, remesh


class BoltCore(unittest.TestCase):
    def setUp(self):
        self.case = a = posts.example(.001)["assembly"]
        a["ties"][0]["core_initial_K"] = 310.
        a["stages"] = a["stages"][:2]
        a["thermal"]["times_s"] = [0, 1, 3]

    def test_implicit(self):
        a = self.case
        for pad in ("hot", "cold"):
            a["bodies"][pad]["fixed_K"] = {"mount": 300}
        history = import_contact.solve(**a)["result"]["history"]
        prev = 310
        for row, dt in zip(history, (1,2), strict=True):
            tie = row["structure"]["ties"][0]
            prev = 300+(prev-300)/(1+.08*dt/.4)
            self.assertAlmostEqual(tie["core_K"], prev)
            self.assertAlmostEqual(tie["a_to_core_W"], .04*(300-prev))
            self.assertAlmostEqual(tie["core_to_b_W"], .04*(prev-300))
            self.assertAlmostEqual(tie["expansion_m"], .02e-5*(prev-300), places=13)
            self.assertAlmostEqual(row["imbalance_J"], 0.)

    def test_stream_and_remesh(self):
        a = self.case
        last = import_contact.solve(**a)["result"]["history"][-1]["tie_cores"][0]
        with TemporaryDirectory() as temp:
            root = Path(temp)/"core"
            opts = dict(source="synthetic", revision="test", analysis="import_contact")
            field_store.stream(root, a, stop=1, **opts)
            field_store.stream(root, a, resume=True, **opts)
            self.assertAlmostEqual(field_store.audit(root)["tie_storage_J"], .4*(last["core_K"]-310))
            audit = field_store.audit(root, start=1)
            self.assertAlmostEqual(audit["imbalance_J"], 0.)
            self.assertAlmostEqual(audit["tie_storage_J"], 2*last["storage_W"])
        new = remesh.solve(a, deepcopy(a), transfer="continue")["transferred_case"]
        self.assertEqual(new["ties"][0]["core_initial_K"], last["core_K"])

    def test_pulse(self):
        a = self.case
        a["vibration"] = dict(stage=0, count=2, transient=dict(
            dashpots=[dict(a=["hot","mount"], b=["cold","mount"], axis=[0,0,1],
                           damping_N_s_m=10, heat_fractions=[.2,.5])],
            mass_per_s=200, times_s=[0., 2e-6, 4e-6], heat=dict(friction_heat_to_faces=[.3]),
            base_m_s2=[[0,0,0], [0,0,100], [0,0,0]]))
        result = import_contact.solve(**a)
        prev = result["result"]["history"][0]["tie_cores"][0]["core_K"]
        for step in result["vibration"]["transient"][1:]:
            heat = step["heat"]
            core = heat["tie_cores"][0]
            self.assertAlmostEqual((core["core_K"]-prev)*.4, core["storage_W"]*2e-6, places=12)
            self.assertLess(core["core_K"], prev)
            self.assertAlmostEqual(heat["imbalance_J"], 0.)
            prev = core["core_K"]

    def test_deadline(self):
        job = posts.example()
        job["assembly"]["ties"][0].update(core_initial_K=305, conductance_W_K=1e-6)
        r = bench.solve(**dict(job, max_extensions=1, limit_rad=.1))
        self.assertGreater(r["attempts"][-1]["last"]["max_error_K"], 4)
        self.assertEqual(r["phases"]["cool"]["status"], "unresolved")
