from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from os_physics import examples, project, segment_store as store


class Segments(unittest.TestCase):
    def test_restart(self):
        for name,seq,hist in [("solid_pulse","segments","steps"),("follower_solid","steps","history")]:
            case = examples.load("analysis/"+name)
            direct = project.run(case,name)
            with TemporaryDirectory() as root:
                path = Path(root)/"store"
                n = store.create(path,case,analysis=name,source="synthetic",revision="test",
                                 schedule=iter(case.pop(seq)))
                with self.assertRaisesRegex(ValueError,"revision"):
                    store.advance(path,revision="other")
                self.assertEqual(store.advance(path,revision="test",time_budget_s=0)["advanced"],0)
                self.assertEqual(store.advance(path,revision="test",budget=1)["advanced"],1)
                self.assertEqual(store.advance(path,revision="test")["advanced"],n-1)
                for i,row in enumerate(direct[hist]):
                    self.assertEqual(store.sample(path,i)["result"][hist],[row])
                self.assertEqual(store.sample(path,n-1)["result"]["restart"],direct["restart"])
                self.assertEqual(store.advance(path,revision="test",replay=True)["advanced"],n)
                db = sqlite3.connect(path)
                db.execute("UPDATE results SET raw='{}' WHERE i=0")
                db.commit()
                db.close()
                with self.assertRaisesRegex(ValueError,"damaged"):
                    store.advance(path,revision="test")

    def test_release(self):
        r = examples.solve("workflow/release")["steps"]
        last = r["seat"]["fields"]["history"][-1]["bodies"]["shoe"]
        case = r["release"]["case"]
        self.assertEqual(case["thermal"]["initial_K"],last["temperature_K"])
        x = np.array(case["structure"]["nodes_m"])
        np.testing.assert_array_equal(x+case["initial"]["relative_m"],last["current_m"])
        rows = r["release"]["fields"]["steps"]
        self.assertGreater(sum(q["damping_J"] for q in rows),0)
        self.assertEqual(rows[0]["switch_J"],0.)
        # Uniaxial normal contact on the clamped shoe stores elastic strain energy.
        stress = np.array(last["stress_Pa"])
        cells = x[case["structure"]["tetrahedra"]]
        volumes = abs(np.linalg.det(cells[:,1:]-cells[:,:1]))/6
        density = (np.sum(stress[:,:3]**2,axis=1)+2*np.sum(stress[:,3:]**2,axis=1))/(2*1e9)
        self.assertAlmostEqual(rows[0]["before_J"],float(volumes@density),places=16)

    def test_local_resume_review(self):
        with TemporaryDirectory() as root:
            path = Path(root)/"pulse"
            case = examples.load("analysis/solid_pulse")
            store.create(path,case,analysis="solid_pulse",source="synthetic",revision="t")
            fields = ["steps/0/damping_J"]
            def run(prev=None,**kwargs):
                return store.advance(path,revision="t",fields=fields,
                                     checkpoint=prev and prev["checkpoint"],**kwargs)
            a = run(budget=1)
            b = run(a,budget=1)
            self.assertEqual(b["verified"],"local")
            with self.assertRaisesRegex(ValueError,"stale"):
                run(a)
            with self.assertRaisesRegex(ValueError,"incompatible"):
                run(b,replay=True)
            c = run(b)
            self.assertEqual(c["summary"],run()["summary"])
            expected = [s["damping_J"] for s in project.run(case,"solid_pulse")["steps"]]
            row = c["summary"][fields[0]]
            self.assertEqual(row["sum"],sum(expected))
            self.assertEqual(row["max"]["index"],expected.index(max(expected)))
            d = run(budget=2,replay=True)
            e = run(d,replay=True)
            self.assertEqual(e["advanced"],1)
            self.assertEqual(e["summary"],c["summary"])
            self.assertEqual(d["processed"],2)
            d["checkpoint"]["state"]["next"] = 3
            with self.assertRaisesRegex(ValueError,"checksum"):
                run(d,replay=True)

    def test_scope_of_trust(self):
        with TemporaryDirectory() as root:
            path = Path(root)/"pulse"
            store.create(path,examples.load("analysis/solid_pulse"),analysis="solid_pulse",
                         source="synthetic",revision="t")
            def run(**kwargs):
                return store.advance(path,revision="t",**kwargs)
            token = run(budget=2)["checkpoint"]
            db = sqlite3.connect(path)
            with db:
                db.execute("UPDATE results SET raw='{}' WHERE i=0")
            self.assertEqual(run(checkpoint=token,budget=0)["processed"],2)
            with self.assertRaisesRegex(ValueError,"damaged result 0"):
                run()
            with db:
                db.execute("UPDATE plan SET raw='{}' WHERE i=2")
            with self.assertRaisesRegex(ValueError,"schedule at 2"):
                run(checkpoint=token)
            with db:
                db.execute("UPDATE results SET raw='{}' WHERE i=1")
            with self.assertRaisesRegex(ValueError,"damaged result 1"):
                run(checkpoint=token)
            db.close()
