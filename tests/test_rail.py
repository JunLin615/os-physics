import json
from pathlib import Path
from unittest import TestCase

import numpy as np
from scipy.integrate import quad

from os_physics import solve


class Rail(TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/rail.json").read_text())

    def test_reverse(self):
        a, b, c = solve(self.case)["history"]
        # 3 N Coulomb cap, 3 um elastic travel. From 0 to 12 mm, reverse
        # through 4 um (stick), then return to origin.
        for row, shear, stroke, midpoint in [(a, 3, .011997, .005-.0060015),
                                              (b, -1, 0., 0.),
                                              (c, -3, .011994, .005-.005997)]:
            rail = row["rail"]
            r = np.array(rail["reaction_N"])
            np.testing.assert_allclose(r.sum(axis=0), [10, -shear, 0], atol=1e-10)
            nodes = np.array(self.case["rail"]["nodes_m"])
            energy = np.array(rail["slip_work_J"])
            self.assertTrue(np.all(energy >= 0))
            self.assertAlmostEqual(energy.sum(), 3*stroke, places=13)
            self.assertAlmostEqual(energy @ nodes, 3*stroke*midpoint, places=14)
            self.assertAlmostEqual(row["resultants"][0]["shear_elastic_J"],
                                   shear**2/2e6, places=14)
            self.assertAlmostEqual(sum(rail["external_W"]), row["friction_external_W"])
            self.assertAlmostEqual(sum(row["friction_nodal_W"]), 3*stroke*.25)
        self.assertGreater(min(a["rail"]["crossings"]), 1)
        self.assertGreater(max(b["rail"]["crossings"]), 0)

    def test_material_distribution(self):
        nodes = np.array(self.case["rail"]["nodes_m"])
        row = solve(self.case)["history"][0]
        # Each y edge carries half the load. Integrate nodal hat functions
        # versus prescribed travel, independently of the transfer routine.
        expected = []
        for hat in np.eye(len(nodes)):
            expected.append(sum(quad(lambda d: 1.5*np.interp(y-d, nodes, hat),
                                     3e-6, .012, points=y-nodes)[0] for y in (0., .01)))
        np.testing.assert_allclose(row["rail"]["slip_work_J"], expected, atol=1e-15)
        np.testing.assert_allclose(nodes @ np.array(row["rail"]["reaction_N"]),
                                   -.007*np.array([10, -3, 0]), atol=1e-15)

    def test_bounds(self):
        for field, value in [("direction", [1, 0, 0]), ("nodes_m", [-.01, .02]),
                             ("nodes_m", [-1, 0, 0, 1])]:
            with self.assertRaisesRegex(ValueError, "rail"):
                solve(dict(self.case, rail=dict(self.case["rail"], **{field: value})))
        self.case["steps"][0]["support_m"][0][2] = 1e-6
        with self.assertRaisesRegex(ValueError, "translation"):
            solve(self.case)

    def test_release(self):
        self.case["slip_rule"] = "linear"
        # At yield, halve normal pressure while moving 9 mm. Tangential
        # drive supplies the integral of the 3 to 1.5 N force ramp.
        # Then unload at zero travel, releasing all remaining spring energy.
        self.case["steps"] = [dict(support_m=[[x, y, 0]]) for x, y in
                              [(0., 3e-6), (.5e-6, .009003), (1e-6, .009003)]]
        a, b, c = solve(self.case)["history"]
        nodes = np.array(self.case["rail"]["nodes_m"])
        stored = lambda row: row["resultants"][0]["shear_elastic_J"]
        for row, work, center in [(b, .009*2.25+stored(a)-stored(b), .005-3e-6-.009*4/9),
                                  (c, 1.125e-6, .005-.009003)]:
            heat = np.array(row["rail"]["slip_work_J"])
            self.assertAlmostEqual(heat.sum(), work, places=14)
            self.assertAlmostEqual(heat @ nodes, work*center, places=14)
            self.assertAlmostEqual(sum(row["rail"]["external_W"]), work*.75, places=14)
        self.assertAlmostEqual(stored(c), 0)
        with self.assertRaisesRegex(ValueError, "linear"):
            solve(dict(self.case, slip_rule="endpoint"))

    def test_images(self):
        from benchmarks.rail_temperature import case, images
        data = case()
        energy = 0.
        for t, row in enumerate(solve(data)["history"], 1):
            energy += row["friction_external_W"]  # 1 s each
            rail = row["rail"]
            self.assertAlmostEqual(energy, rail["stored_J"], places=13)
            self.assertAlmostEqual(300+energy/.24, rail["mean_K"], places=12)
            np.testing.assert_allclose(rail["temperature_K"], images(t, data["rail"]["nodes_m"]),
                                       rtol=0, atol=[.00052, 1e-11, .000017][t-1])

    def test_ramp_split(self):
        from benchmarks.rail_temperature import case
        data = case(48)
        data["slip_rule"] = "linear"
        data["steps"] = [dict(support_m=[[x, y, 0]]) for x, y in
                         [(0., 3e-6), (.5e-6, .009003), (1e-6, .009003)]]
        original = solve(data)["history"]
        data["steps"].insert(1, dict(support_m=[[.25e-6, .004503, 0]]))
        data["steps"].insert(3, dict(support_m=[[.75e-6, .009003, 0]]))
        data["thermal"]["times_s"] = [0, 1, 1.5, 2, 2.5, 3]
        refined = solve(data)["history"]
        for i in (1, 2):
            np.testing.assert_allclose(original[i]["rail"]["temperature_K"],
                                       refined[2*i]["rail"]["temperature_K"], rtol=0, atol=1e-11)

    def test_rail_thermal_inputs(self):
        from benchmarks.rail_temperature import case
        with self.assertRaisesRegex(ValueError, "modes"):
            solve(case(0))
        with self.assertRaisesRegex(ValueError, "friction_heat"):
            solve(dict(case(), friction_heat_to_faces=None))

    def test_uniform_source(self):
        from benchmarks.rail_temperature import case, images
        data = case()
        width = .0016
        data["rail"]["thermal"]["source_width_m"] = width
        for t, row in enumerate(solve(data)["history"], 1):
            rail = row["rail"]
            np.testing.assert_allclose(rail["temperature_K"], images(t, data["rail"]["nodes_m"], width),
                                       atol=1e-6, rtol=0)
        self.assertAlmostEqual(rail["stored_J"], .05397975)
        for invalid in (-1., .0021):
            data["rail"]["thermal"]["source_width_m"] = invalid
            with self.assertRaises(ValueError):
                solve(data)
