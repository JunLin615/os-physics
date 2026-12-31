import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import examples, layer_contact, mesh, rebuild_p1


def plate():
    return json.loads((Path(__file__).parents[1]/"studies/rebuild_p1.json").read_text())


class Rebuild(unittest.TestCase):
    def test_plate(self):
        job = plate()
        result = rebuild_p1.solve(**job)
        y = np.asarray(job["rebuilt"]["nodes_m"])[:,1]
        np.testing.assert_allclose(result["initial_K"],300+1000*y,atol=1e-10,rtol=0.)
        np.testing.assert_allclose(np.array(result["displacement_m"])[:,2],1e-4*y,atol=1e-18)
        for side in ("before_J","after_J"):
            self.assertAlmostEqual(result[side],(1e6+2e6)*1e-6*5)
        self.assertAlmostEqual(result["patches"]["load"]["target_m2"],.0002)

    def test_labels_and_loss(self):
        job = plate()
        job["rebuilt"]["faces"]["load"].pop()
        with self.assertRaisesRegex(ValueError,"footprint"):
            rebuild_p1.solve(**job)
        job = plate()
        job["rebuilt"]["cell_regions"][0] = "right"
        with self.assertRaisesRegex(ValueError,"local P1 coverage"):
            rebuild_p1.solve(**job)
        job = plate()
        for k in ("reference","rebuilt"):
            job[k]["faces"] = {}
        for p in job["rebuilt"]["nodes_m"]:
            p[2] /= 2
        job["temperature_K"] = 300.
        with self.assertRaisesRegex(ValueError,"source P1 coverage"):
            rebuild_p1.solve(**job)

    def test_assembly(self):
        seed = examples.load("analysis/wear_study")["seed"]
        seed.update(wear_m3_J=dict(upper=0.,lower=0.))
        seed["fixtures"].append(dict(face=["base","x+"], stiffness_N_m3=1e9))
        seed["fixtures"].append(dict(face=["base","z-"], fixed_K=300.))
        seed["stages"][0].update(loads=[dict(face=["cap","x+"],force_N=[0,0,-3])],
                                 heaters=[dict(face=["pad","z+"],power_W=2.)])
        stage = layer_contact.solve(**seed)["stages"][0]
        replacements = {}
        z = 0.
        for layer, n in zip(seed["layers"],[2,1,3]):
            h = layer["thickness_m"]
            m = mesh.solve([n,1,1],[.04,.04,h],seed["frame"],[0.,0.,z])
            m.update(cell_regions=[layer["material"]]*len(m["tetrahedra"]))
            replacements[layer["name"]] = m
            z += h
        out = layer_contact.worn_path(stage,times_s=[0,1],stages=seed["stages"],meshes=replacements)
        step, = out["stages"]
        case = step["case"]
        self.assertEqual(len(case["structure"]["fixed"]),(12+8+16)*3)
        self.assertEqual(len(case["thermal"]["fixed_K"]),6)
        self.assertEqual(len(case["foundations"][0]["faces"]),2)
        self.assertEqual(len(case["patches"][1]["faces"]),6)
        self.assertEqual(len(case["patches"][1]["other"]),2)
        for row in case["metadata"]["rebuild"].values():
            self.assertAlmostEqual(row["difference_J"],0.,places=9)
        np.testing.assert_allclose(np.sum(case["steps"][0]["loads_N"],axis=0),[0,0,-3])
        self.assertAlmostEqual(sum(case["steps"][0]["extra_power_W"]),2.)
        seat = step["summary"][0]["seats"][1]
        self.assertAlmostEqual(seat["force_N"][0],-2e4*.04**2)
        self.assertAlmostEqual(seat["slip_work_J"],0.,places=12)
