import json
import unittest

import numpy as np

from os_physics import solid_pulse
from test_pulse_area import area_case


def nested(mode, offsets=(.25, .5)):
    job = area_case(0, 0.)
    job["stops"]["search"] = mode
    p, s = job["preload"], job["structure"]
    patch = p["patches"][0]
    for i, offset in enumerate(offsets, 1):
        # Separate reference blocks. Move only target blocks to the first source.
        base = 8*i
        s["nodes_m"].extend([[x+2*i,y,z] for x,y,z in s["nodes_m"][:8]])
        s["tetrahedra"].extend([[base+j for j in t] for t in s["tetrahedra"][:2]])
        s["material_ids"].extend([0,0])
        s["fixed"].extend(range(3*base,3*base+24))
        p["displacement_m"].extend([[0.]*3]*4+[[offset-2*i,0.,0.]]*4)
        patch["faces"].append([base,base+1,base+2])
        patch["other"].append([base+4,base+5,base+6])
        for k in ("pressure_Pa","effective_gap_m","shear_Pa"):
            p[k].extend(p[k][:3])
        p["stress_Pa"].extend(p["stress_Pa"][:2])
        job["thermal"]["initial_K"].extend([300.]*8)
        job["segments"][0]["loads_N"].extend([[0.]*3]*8)
    job["initial"] = dict(source_shear_Pa=[[0.,4.]]*3+[[0.,0.]]*(3*len(offsets)))
    return job


class Shares(unittest.TestCase):
    def test_nested(self):
        # Areas to the right of x=0, 1/4, 1/2 are 1/2, 9/32 and 1/8.
        a, b, c = 7/32, 5/32, 1/8
        shares = np.array([a+b/2+c/3,b/2+c/3,c/3])
        for mode in ("swept","area"):
            job = nested(mode)
            result = solid_pulse.solve(**job)
            step = result["steps"][0]
            face = step["stops"]
            g = face["geometry"]
            self.assertEqual(set(g["multiplicity"]), {1,2,3})
            np.testing.assert_allclose(np.bincount(g["target"],g["area_m2"]), shares)
            self.assertAlmostEqual(g["projected_m2"], .5)
            self.assertAlmostEqual(g["entered_m2"], 0.)
            self.assertAlmostEqual(sum(face["force_N"]),60.)
            np.testing.assert_allclose(face["source_coverage"], [1.,0.,0.])
            np.testing.assert_allclose(face["source_shear_Pa"], job["initial"]["source_shear_Pa"],atol=1e-12)
            self.assertLess(abs(step["mechanical_residual_J"]),1e-13)
            if mode == "swept":
                impulse = np.array(face["trace_impulse_N_s"]).reshape(3,8,3)
                np.testing.assert_allclose(impulse[:,4:,1].sum(axis=1), -4*.04*shares)
                np.testing.assert_allclose(impulse.sum(axis=(0,1)),0.,atol=1e-14)
            job["segments"] *= 2
            whole = solid_pulse.solve(**job)
            del job["initial"]
            job["segments"] = job["segments"][:1]
            tail = solid_pulse.solve(**job, restart=json.loads(json.dumps(result["restart"])))
            self.assertEqual(whole["restart"],tail["restart"])

    def test_linear_field(self):
        job = nested("swept",(.5,))
        # q_y = 3 + 6x. Total 2.5 N. The smaller target gets half
        # the integral over x >= 1/2 where the centroid is at 2/3.
        values = [[0.,3.],[0.,9.],[0.,3.]]
        job["initial"]["source_shear_Pa"][:3] = values
        face = solid_pulse.solve(**job)["steps"][0]["stops"]
        np.testing.assert_allclose(face["source_shear_Pa"][:3],values,atol=1e-12)
        impulse = np.array(face["trace_impulse_N_s"])
        self.assertAlmostEqual(impulse[:3,1].sum(),.04*2.5)
        self.assertAlmostEqual(impulse[12:,1].sum(),-.04*7/16)

    def test_crossed(self):
        job = nested("swept",(.25, .0))
        # Second extra face starts at y=1/4, first at x=1/4.
        job["preload"]["displacement_m"][20:] = [[-4.,.25,0.]]*4
        face = solid_pulse.solve(**job)["steps"][0]["stops"]
        g = face["geometry"]
        # Unique square of side 1/4, two disjoint wings and common corner.
        extra = (9/32-1/8)/2+1/24
        np.testing.assert_allclose(np.bincount(g["target"], g["area_m2"]),
                                   [.5-2*extra,extra,extra])
        np.testing.assert_allclose(face["source_shear_Pa"][:3], [[0.,4.]]*3,atol=1e-12)

    def test_open_partner(self):
        for mode in ("area", "swept"):
            job = nested(mode, (.25, .5))
            p = job["preload"]
            p["displacement_m"][12:16] = [[-1.75,0.,-.02]]*4
            p["effective_gap_m"][3:6] = [.01]*3
            p["pressure_Pa"][3:6] = [0.]*3
            result = solid_pulse.solve(**job)
            row = result["steps"][0]
            face = row["stops"]
            g = face["geometry"]
            np.testing.assert_allclose(np.bincount(g["target"], g["area_m2"]),
                                       [7/16,0.,1/16])
            self.assertAlmostEqual(sum(face["force_N"]),60.)
            self.assertAlmostEqual(sum(face["conductance_W_K"]),30.)
            self.assertAlmostEqual(face["source_coverage"][0],1.)
            self.assertLess(abs(row["mechanical_residual_J"]),1e-13)
            self.assertLess(abs(row["thermal_residual_J"]),1e-12)

    def test_compression_front(self):
        from os_physics._pulse_area import _eligible
        # One partner loaded everywhere, the other only for x > 1/2.
        depths = [np.ones(3), np.array([-.5,.5,-.5])]
        def shares():
            for k in range(2):
                yield sum(abs(np.linalg.det(cell[[0,i-1,i]]))/copies
                          for cell,copies in _eligible(np.eye(3),(0,1),depths,k)
                          for i in range(2,len(cell)))
        np.testing.assert_allclose(list(shares()),[7/8,1/8])
        depths[0] *= -1
        np.testing.assert_allclose(list(shares()),[3/8,5/8])
