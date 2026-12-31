from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

import numpy as np

from benchmarks.cavity import case
from os_physics import _radiation, assembly, examples, field_store, solve
from os_physics.thermal import SIGMA


class OpenCavity(TestCase):
    def test_isolated_insert(self):
        # All convex faces see only a prescribed radiative reservoir.
        model = case(5)
        wall = model["cavities"][0]
        wall.update(faces=wall["faces"][12:], emissivity=.5, surroundings_K=300, subdivisions=2,
                    emissivity_law=dict(temperature_K=[300, 400], scale=[1., 1.5]))
        result = solve(model)
        self.assertAlmostEqual(result["balance_W"], 0.)
        self.assertAlmostEqual(result["cavities"][0]["surroundings_out_W"], 1.)
        model["fixed_K"].update({str(i): 350. for i in range(64, 72)})
        for bath in (300., 360.):
            wall["surroundings_K"] = bath
            result = solve(model)
            report = result["cavities"][0]
            expected = .625*6*.05**2*SIGMA*(350**4-bath**4)
            self.assertAlmostEqual(report["surroundings_out_W"], expected)
            self.assertAlmostEqual(sum(report["emitted_W"])-sum(report["absorbed_W"]), expected)
            self.assertAlmostEqual(result["balance_W"], 0.)
            np.testing.assert_allclose(report["subface_emissivity"], .625)

    def test_partial_opening(self):
        model = case(10)
        wall = model["cavities"][0]
        wall.update(faces=wall["faces"][2:], emissivity=.55, surroundings_K=290,
                    emissivity_law=dict(temperature_K=[270, 400], scale=[1.1, .7]))
        structure = model["structure"]
        x = np.array(structure["nodes_m"])
        c = _radiation.Cavity(x, assembly._patch_reader(x, structure["tetrahedra"]), "bench", **wall)
        f = np.array(c.audit["view_factors"])
        np.testing.assert_allclose(f.sum(axis=1)+c.audit["escape"], 1., atol=3e-13, rtol=0)
        np.testing.assert_allclose(c.area[:, None]*f, c.area*f.T)
        self.assertAlmostEqual(c.area @ c.audit["escape"], .1**2, delta=.0005)
        t = np.linspace(280., 385., len(x))
        d = np.cos(np.arange(len(x)))
        derivative = c.evaluate(t, True)[2] @ d
        fd = (c.evaluate(t+.001*d, False)[0]-c.evaluate(t-.001*d, False)[0])/.002
        np.testing.assert_allclose(fd, derivative, atol=1e-10, rtol=0)
        model.update(times_s=[0, 5], initial_K=[300]*72, capacity_J_m3K=[1e5], power_scale=[1])
        audit = solve(model)["intervals"][0]
        self.assertAlmostEqual(audit["imbalance_J"], 0.)
        self.assertAlmostEqual(audit["cavity_surroundings_J"]["0"], sum(audit["cavity_J"][0]))

    def test_port_history(self):
        job = examples.load("analysis/open_cavity")
        opts = dict(analysis="import_contact", revision="trial", source="synthetic")
        with TemporaryDirectory() as directory:
            path = Path(directory)/"run"
            field_store.stream(path, job, stop=1, **opts)
            field_store.stream(path, job, resume=True, **opts)
            audit = field_store.audit(path)
        net = np.array(audit["cavity_pairs_J"]["0"])
        np.testing.assert_allclose(net, -net.T)
        out = audit["cavity_surroundings_J"]["0"]
        self.assertAlmostEqual(out, net[:, -1].sum())
        self.assertAlmostEqual(out, sum(audit["cavity_out_J"][0]))
        self.assertGreater(out, 0.)
        self.assertAlmostEqual(audit["imbalance_J"], 0.)

    def test_invalid_law_and_port(self):
        model = case(5)
        wall = model["cavities"][0]
        wall["surroundings_K"] = 290
        with self.assertRaisesRegex(ValueError, "no sampled escape"):
            solve(model)
        del wall["surroundings_K"]
        wall["emissivity_law"] = dict(temperature_K=[300, 400], scale=[1., 1.1])
        with self.assertRaisesRegex(ValueError, "emissivity"):
            solve(model)

    def test_two_reservoirs(self):
        model = case(5)
        wall = model["cavities"][0]
        wall.update(faces=wall["faces"][12:], emissivity=.5, surroundings_K=[270., 390.],
                    escape_fractions=[[.25, .75]]*12, subdivisions=2,
                    emissivity_law=[None, dict(temperature_K=[300,400], scale=[1.,1.5])]*6)
        model["fixed_K"].update({str(i): 350. for i in range(64, 72)})
        report = solve(model)["cavities"][0]
        expected = .5625*6*.05**2*SIGMA*(350**4-.25*270**4-.75*390**4)
        self.assertAlmostEqual(report["surroundings_out_W"], expected)
        self.assertAlmostEqual(sum(report["port_net_W"]), expected)
        self.assertGreater(report["port_net_W"][0], 0)
        self.assertLess(report["port_net_W"][1], 0)
        wall["escape_fractions"][0] = [.5, .6]
        with self.assertRaisesRegex(ValueError, "partition"):
            solve(model)

    def test_two_port_restart(self):
        job = examples.load("analysis/cavity_zones")
        report = examples.solve("analysis/cavity_zones")["cavities"][0]
        for row, flows, total in zip(report["net_to_W"], report["port_net_W"], report["surroundings_out_W"]):
            np.testing.assert_allclose(np.array(row), -np.transpose(row))
            self.assertAlmostEqual(sum(flows), total)
            self.assertGreater(row[-1][-2], 0.)
        opts = dict(analysis="import_contact", revision="trial", source="synthetic")
        with TemporaryDirectory() as directory:
            path = Path(directory)/"run"
            field_store.stream(path, job, stop=1, **opts)
            field_store.stream(path, job, resume=True, **opts)
            audit = field_store.audit(path)
        net = np.array(audit["cavity_pairs_J"]["0"])
        self.assertEqual(net.shape, (6, 6))
        self.assertAlmostEqual(audit["cavity_surroundings_J"]["0"], net[:, -2:].sum())
        self.assertAlmostEqual(audit["imbalance_J"], 0.)
