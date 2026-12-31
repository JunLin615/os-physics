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
