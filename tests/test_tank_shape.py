import unittest

from benchmarks.tank_shape import case, replay, screen
from os_physics.calorimetry import solve


class TankShape(unittest.TestCase):
    def test_bound_persists(self):
        data = case(-.02)
        data["mass_balance"]["tank"]["initial_study"] = dict(
            source="nominal start",samples=[dict(probability=1.)])
        fit = solve(**data)["mass_balance"]["tank"]["attempts"][0]
        self.assertEqual(fit["status"],"unresolved_wall_fit")
        self.assertEqual(fit["combined"]["rank"],4)
        self.assertNotIn("ledger",fit)
        self.assertNotIn("log_covariance",fit)
        self.assertNotIn("capacity_J_K",fit)
        info = fit["diagnostic"]
        self.assertEqual(info["reasons"],["active_bounds"])
        self.assertEqual(info["active_bounds"],{"capacity_J_K":"lower"})
        self.assertAlmostEqual(info["candidate"]["capacity_J_K"],2.)
        self.assertGreater(info["half_chi_square_gradient_log"]["capacity_J_K"],0.)
        study = fit["initial_study"]
        self.assertEqual(study["status"],"incomplete_fits")
        self.assertEqual(study["samples"][0]["diagnostic"],info)

    def test_independent_replay(self):
        for tilt in (-.02,.02):
            fit = solve(**case(tilt,1.))["mass_balance"]["tank"]["attempts"][0]
            states = replay(fit,tilt)
            self.assertAlmostEqual(states[-1,3],fit["ledger"]["total"]["exported_J"],places=7)
            self.assertAlmostEqual(states[-1,3]-states[12,3],fit["ledger"]["test"]["exported_J"],places=7)

    def test_shape_uncertainty(self):
        failed = screen()
        self.assertEqual(failed["status"],"incomplete_fits")
        self.assertNotIn("test",failed)
        self.assertNotIn("total",failed)
        result = screen(1.)
        a,nominal,b = result["rows"]
        self.assertLess(a["capacity_J_K"],2.)
        self.assertLess(nominal["new_probe_rmse_K"],1e-7)
        self.assertLess(abs(nominal["new_export_error_J"]),1e-7)
        for row in (a,b):
            self.assertGreater(row["new_probe_rmse_K"],row["probe_test_rmse_K"])
        for key in ("test","total"):
            mean = result[key]["mean_J"]
            variance = sum(.5*(row[key]["std_J"]**2+(row[key]["export_J"]-mean)**2)
                           for row in (a,b))
            self.assertAlmostEqual(result[key]["std_J"]**2,variance)
