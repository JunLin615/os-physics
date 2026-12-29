import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class Sliding(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/sliding.json").read_text())

    def test_stretch_and_return(self):
        first, last = solve(self.case)["history"]
        self.assertEqual(first["segments"][1], [0, 1, 2])
        # B velocity at x is 1 + (x-t)/(3+t) in mm per unit stroke.
        travel = np.log(4/3)*np.array([20., 22.])*1e-3
        for row, dt, unload in [(first, 1, .0005), (last, 2, .001)]:
            np.testing.assert_allclose(row["slip_m"], travel-unload)
            self.assertAlmostEqual(sum(row["reaction_a_N"]+row["reaction_b_N"]), 0)
            self.assertAlmostEqual(row["stored_J"], .000375)
            self.assertAlmostEqual(row["imbalance_J"], 0, places=14)
            for field, fraction in [("heat_a_W", .3), ("heat_b_W", .7)]:
                self.assertAlmostEqual(dt*sum(row[field]), fraction*row["dissipated_J"])

    def test_refine_and_translate(self):
        first = solve(self.case)["history"][0]
        self.case["times_s"] = [0, .5, 1]
        for key in ("a_m", "b_m"):
            x, y = np.array(self.case[key][:2])
            self.case[key] = [x.tolist(), ((x+y)/2+.001).tolist(), (y+.002).tolist()]
        a, b = solve(self.case)["history"]
        for key in ("heat_a_W", "heat_b_W"):
            np.testing.assert_allclose(first[key], (np.array(a[key])+b[key])/2)
        self.assertAlmostEqual(a["dissipated_J"]+b["dissipated_J"], first["dissipated_J"])

    def test_material_lock(self):
        self.case["a_m"] = [row[1:3] for row in self.case["b_m"]]
        for row in solve(self.case)["history"]:
            self.assertEqual(row["dissipated_J"], 0)
            self.assertAlmostEqual(row["stored_J"], 0)

    def test_missing_coverage(self):
        self.case["a_m"][1][1] = .014
        with self.assertRaisesRegex(ValueError, "cover"):
            solve(self.case)

    def test_two_body_storage(self):
        self.case["times_s"] = [5, 6, 8]
        self.case["network"] = dict(power_W=[0]*6, initial_K=[300]*6,
                                    capacity_J_K=[.01]*6, links=[[0, 1, .02], [3, 4, .01]])
        r = solve(self.case)
        self.assertEqual(r["thermal"]["origin_s"], 5)
        self.assertEqual(r["thermal"]["times_s"], [0, 1, 3])
        total = sum(row["dissipated_J"] for row in r["history"])
        rise = np.array(r["thermal"]["temperature_K"])-300
        self.assertAlmostEqual(.01*sum(rise[:2]), .3*total)
        self.assertAlmostEqual(.01*sum(rise[2:]), .7*total)
        self.case["network"]["times_s"] = [0, 1, 3]
        with self.assertRaisesRegex(ValueError, "sliding supplies"):
            solve(self.case)

    def test_series_springs_and_reversal(self):
        # 1 kN/m in series with 1 kN/m, 0.5 N cap. Yield at 1 mm command.
        self.case.update(times_s=[0, 1, 2, 3, 4],
                         a_m=[[.001], [.005], [.004], [.003], [.002]],
                         b_m=[[0, .00125, .003, .006]]*5,
                         stiffness_N_m=[1000], normal_N=[2], drive_N_m=[1000])
        rows = solve(self.case)["history"]
        self.assertEqual(rows[0]["segments"], [[0, 1, 2]])
        self.assertEqual(rows[3]["segments"], [[2, 1]])
        np.testing.assert_allclose([x["actual_a_m"][0] for x in rows],
                                   [.0045, .004, .0035, .0025])
        np.testing.assert_allclose([x["reaction_a_N"][0] for x in rows],
                                   [-.5, 0, .5, .5], atol=1e-14)
        np.testing.assert_allclose([x["dissipated_J"] for x in rows],
                                   [.0015, 0, 0, .0005], atol=1e-15)
        for x in rows:
            self.assertAlmostEqual(x["stored_J"], 2*x["drive_stored_J"])
            self.assertAlmostEqual(x["imbalance_J"], 0, places=14)

    def test_compliant_stretched_subdivision(self):
        self.case["drive_N_m"] = [1000, 2000]
        self.case["b_m"][1][1] = .004
        coarse = solve(self.case)["history"]
        self.case["times_s"] = [0, .5, 1, 2, 3]
        for key in ("a_m", "b_m"):
            x, y, z = np.array(self.case[key])
            self.case[key] = np.array([x, (x+y)/2, y, (y+z)/2, z]).tolist()
        fine = solve(self.case)["history"]
        for r, a, b in zip(coarse, fine[::2], fine[1::2]):
            for name in ("reaction_b_N", "actual_a_m"):
                np.testing.assert_allclose(b[name], r[name], atol=1e-14)
            for name in ("heat_a_W", "heat_b_W"):
                np.testing.assert_allclose((np.array(a[name])+b[name])/2, r[name], atol=1e-14)
            self.assertAlmostEqual(r["imbalance_J"], 0, places=14)

    def test_drive_coverage_and_input(self):
        self.case["drive_N_m"] = [0, 1000]
        with self.assertRaisesRegex(ValueError, "drive_N_m"):
            solve(self.case)
        self.case["drive_N_m"] = [1000, 2000]
        self.case["a_m"][1][-1] = .0134  # command can overhang
        solve(self.case)
        self.case["a_m"][1][-1] = .0136
        with self.assertRaisesRegex(ValueError, "cover"):
            solve(self.case)

    def test_residence_includes_stick(self):
        # Fixed track. A travels across both segments at uniform speed.
        self.case.update(times_s=[3, 5], a_m=[[0], [.004]], b_m=[[0, .002, .004]]*2,
                         stiffness_N_m=[100], normal_N=[10], contact_W_K=[.02],
                         network=dict(power_W=[0]*4, initial_K=[310, 300, 300, 300],
                                      capacity_J_K=[.01]*4, integrator="exponential",
                                      fixed_K={"1": 300, "2": 300, "3": 300}))
        r = solve(self.case)
        row = r["history"][0]
        self.assertEqual(row["dissipated_J"], 0)
        g = np.zeros(4)
        for a, b, link in row["contact_links"]:
            g[b] += link
        np.testing.assert_allclose(g, [0, .005, .01, .005])
        self.assertAlmostEqual(r["thermal"]["temperature_K"][0], 300+10*np.exp(-4))
        self.assertAlmostEqual(sum(row["contact_W"]), .2*np.exp(-4))

    def test_moving_links_follow_actual_contact(self):
        # Below yield, two equal springs halve actual travel.
        self.case.update(times_s=[0, 1, 2], a_m=[[0], [.004], [0]],
                         b_m=[[0, .002, .004]]*3, drive_N_m=[100],
                         stiffness_N_m=[100], normal_N=[10], contact_W_K=[.02],
                         network=dict(power_W=[0]*4, initial_K=[310, 300, 300, 300],
                                      capacity_J_K=[.01]*4, integrator="exponential"))
        r = solve(self.case)
        for row in r["history"]:
            np.testing.assert_allclose(row["contact_links"], [[0, 1, .01], [0, 2, .01]])
        # Symmetric B nodes, decay rate G*(1/Ca+1/(2*Cb)).
        a, b, c, d = r["thermal"]["temperature_K"]
        self.assertAlmostEqual(a-b, 10*np.exp(-6))
        self.assertAlmostEqual(b, c)
        self.assertEqual(d, 300)
        self.assertAlmostEqual(a+b+c+d, 1210)
        self.assertEqual(len(r["thermal"]["history_K"]), 3)
        self.assertEqual(r["thermal"]["factorizations"], 2)

    def test_switching_neighbours(self):
        self.case.update(times_s=[0, 1, 2], a_m=[[0], [.002], [.004]],
                         b_m=[[0, .002, .004]]*3, stiffness_N_m=[100],
                         normal_N=[10], contact_W_K=[.02],
                         network=dict(power_W=[0]*4, initial_K=[310, 300, 300, 300],
                                      capacity_J_K=[.01]*4))
        r = solve(self.case)
        initial, first, last = r["thermal"]["history_K"]
        self.assertEqual(first[3], initial[3])
        self.assertGreater(last[3], first[3])
        self.assertEqual(first[1], last[1])
        self.assertAlmostEqual(sum(last), sum(initial))
        for x in r["thermal"]["intervals"]:
            self.assertAlmostEqual(x["imbalance_J"], 0, places=14)

    def test_release_and_reclose(self):
        data = json.loads((Path(__file__).parents[1]/"examples/sliding_unload.json").read_text())
        result = solve(data)
        load, release, opened, close = result["history"]
        # Series stiffness 500 N/m. At 1 N, total energy is 1 mJ.
        # Holding the anchor while the cap drops linearly dissipates it all.
        self.assertAlmostEqual(load["stored_J"], .001)
        self.assertEqual(release["segments"], [[0, 1]])
        self.assertAlmostEqual(release["work_a_J"][0], 0)
        self.assertAlmostEqual(release["slip_m"][0], .002)
        self.assertAlmostEqual(release["loss_J"][0], .001)
        # Integrate 2*(1-t) times B shapes on either side of t=1/2.
        np.testing.assert_allclose(release["heat_b_W"],
                                   .0007*np.array([1/12, 19/21, 1/84]))
        self.assertEqual(opened["contact_links"], [])
        self.assertEqual(opened["slip_m"], [0])
        self.assertEqual(close["reaction_a_N"], [.5])
        temp = result["thermal"]["history_K"]
        self.assertEqual(temp[2], temp[3])
        self.assertAlmostEqual(.01*sum(np.array(temp[-1])-300), .001)

    def test_interior_yield_and_restick(self):
        # F_trial=log(1+t) N and cap=.01+.75*t N. Both endpoints
        # are inside the cone. Slip ends at t=1/3 when the rates match.
        self.case.update(times_s=[0, 1], a_m=[[.001], [.003]],
                         b_m=[[0, .004], [0, .008]], stiffness_N_m=[1000],
                         normal_N=[[.04], [3.04]])
        row = solve(self.case)["history"][0]
        self.assertGreater(row["dissipated_J"], 0.)
        end = .26+np.log(2/(4/3))
        self.assertAlmostEqual(row["reaction_a_N"][0], -end)
        self.assertAlmostEqual(row["slip_m"][0], (np.log(2)-end)/1000)
        self.assertAlmostEqual(row["imbalance_J"], 0., places=13)

    def test_constant_load_history(self):
        for drive in (None, [1000, 2000]):
            base = dict(self.case, drive_N_m=drive)
            fixed = solve(base)["history"]
            replay = solve(dict(base, normal_N=[base["normal_N"]]*3))["history"]
            for a, b in zip(fixed, replay):
                for key in ("slip_m", "work_b_J", "heat_b_W", "heat_a_W", "reaction_a_N"):
                    np.testing.assert_allclose(a[key], b[key], atol=1e-14)
        for values in ([[1, 2]], [[1, 2], [-1, 1], [0, 0]]):
            with self.assertRaisesRegex(ValueError, "normal_N"):
                solve(dict(self.case, normal_N=values))

    def test_clearance_cycle(self):
        case = json.loads((Path(__file__).parents[1]/"examples/sliding_clamp.json").read_text())
        result = solve(case)
        # During contact, shear ramps 0 to 0.5 N over 2 mm commanded
        # travel. Elastic extensions consume 1 mm. The rest is slip.
        for row, fraction, work in zip(result["history"], (.5, 1/3), (.001, -.001)):
            self.assertAlmostEqual(row["contact_fraction"][0], fraction)
            self.assertAlmostEqual(sum(x[-1] for x in row["contact_links"]), .01*fraction)
            self.assertAlmostEqual(row["normal_work_J"][0], work)
            self.assertAlmostEqual(row["slip_m"][0], .001)
            self.assertAlmostEqual(row["dissipated_J"], .00025)
            self.assertAlmostEqual(row["total_imbalance_J"], 0., places=14)
        self.assertAlmostEqual(result["history"][0]["total_stored_J"], .00125)
        self.assertAlmostEqual(.01*sum(np.array(result["thermal"]["temperature_K"])-300), .0005)

    def test_independent_contact_times(self):
        case = dict(self.case, closure_m=[[.001, -.003], [-.003, .001], [-.001, -.001]],
                    normal_stiffness_N_m=[2000, 4000])
        case.pop("normal_N")
        r = solve(case)
        self.assertAlmostEqual(r["initial_normal_stored_J"], .001)
        self.assertEqual(r["history"][0]["contact_fraction"], [.25, .25])
        self.assertEqual(r["history"][1]["contact_fraction"], [0., .5])
        # Independent prescribed-force replay with explicit opening knots.
        replay = dict(self.case, times_s=[0, .25, .75, 1, 2, 3],
                      normal_N=[[2, 0], [0, 0], [0, 0], [0, 4], [0, 0], [0, 0]])
        for key in ("a_m", "b_m"):
            replay[key] = np.array([np.interp(replay["times_s"], case["times_s"], col)
                                    for col in np.array(case[key]).T]).T.tolist()
        fine = solve(replay)["history"]
        for row, parts in zip(r["history"], (fine[:3], fine[3:])):
            for name in ("work_a_J", "work_b_J", "loss_J", "slip_m"):
                np.testing.assert_allclose(row[name], np.sum([x[name] for x in parts], axis=0),
                                           atol=1e-14)
            self.assertAlmostEqual(row["total_imbalance_J"], 0., places=13)

    def test_normal_inputs(self):
        case = dict(self.case, closure_m=[[0, 0]]*3, normal_stiffness_N_m=[1, 2])
        with self.assertRaisesRegex(ValueError, "choose"):
            solve(case)
        case.pop("normal_N")
        for update in (dict(closure_m=None), dict(normal_stiffness_N_m=None),
                       dict(normal_stiffness_N_m=[1, -1]), dict(closure_m=[[1]])):
            with self.assertRaises(ValueError):
                solve(dict(case, **update))


class CoupledSliding(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/sliding_coupled.json").read_text())

    def test_normal_feedback_and_heat(self):
        r = solve(self.case)
        clamp, shift, lift = r["history"]
        # At fixed closure of 1 mm, limits are F=±(1-F)/2 N.
        np.testing.assert_allclose([row["normal_N"][0] for row in r["history"]], [2, 2/3, 0])
        self.assertAlmostEqual(clamp["shear_transfer_J"][0], .0005)
        self.assertAlmostEqual(shift["reaction_a_N"][0], -1/3)
        self.assertAlmostEqual(shift["slip_m"][0], .005/3)
        self.assertAlmostEqual(shift["dissipated_J"], .005/9)
        self.assertAlmostEqual(lift["normal_work_J"][0], -.001/3)
        self.assertAlmostEqual(lift["dissipated_J"], .002/9)
        self.assertAlmostEqual(.01*sum(np.array(r["thermal"]["temperature_K"])-300), .007/9)
        for row in r["history"]:
            self.assertAlmostEqual(row["total_imbalance_J"], 0., places=14)

    def test_compliant_limit_and_mirror(self):
        case = dict(self.case, drive_N_m=[1200], closure_m=[[-.0005], [.001], [.0005], [-.001]])
        for key in ("a_m", "b_m"):
            case[key] = (np.array(case[key])+np.arange(4)[:, None]*.0002).tolist()
        uncoupled = solve(dict(case, shear_per_closure=None))["history"]
        zero = solve(dict(case, shear_per_closure=[0]))["history"]
        for row, other in zip(uncoupled, zero):
            for key in ("work_a_J", "work_b_J", "normal_work_J", "heat_b_W", "contact_links"):
                np.testing.assert_allclose(row[key], other[key], atol=1e-14)
        forward = solve(case)["history"]
        reverse = solve(dict(case, shear_per_closure=[-1], a_m=(-np.array(case["a_m"])).tolist(),
                             b_m=(-np.array(case["b_m"])[:, ::-1]).tolist()))["history"]
        for row, other in zip(forward, reverse):
            self.assertAlmostEqual(row["total_imbalance_J"], 0., places=14)
            self.assertAlmostEqual(row["normal_N"][0], other["normal_N"][0])
            np.testing.assert_allclose(row["heat_b_W"], other["heat_b_W"][::-1], atol=1e-14)

    def test_domain(self):
        for beta in ([2], [-3], [1, 1]):
            with self.assertRaisesRegex(ValueError, "shear_per_closure"):
                solve(dict(self.case, shear_per_closure=beta))
        self.case["b_m"][1][1] += .00001
        with self.assertRaisesRegex(ValueError, "rigid translation"):
            solve(self.case)

    def test_external_heat_and_thermostat(self):
        network = self.case["network"]
        # All nodes held at 300 K. The bath extracts 1 mW, a heater
        # adds 2 mW and the thermostat must remove the excess plus slip heat.
        network.update(power_W=[.002, 0, 0, 0], fixed_K={str(i): 300 for i in range(4)},
                       convection=[[0, .001, 299]])
        energy = solve(self.case)["energy"]
        self.assertTrue(energy["includes_normal_work"])
        total = energy["total"]
        self.assertAlmostEqual(total["environment_J"], .003)
        self.assertAlmostEqual(total["external_heat_J"], .006)
        self.assertAlmostEqual(total["work_J"], .007/9)
        self.assertAlmostEqual(total["deposited_J"], .007/9)
        self.assertAlmostEqual(total["sink_J"], .003+.007/9)
        self.assertEqual(total["thermal_change_J"], 0.)
        self.assertAlmostEqual(energy["peak_abs_imbalance_J"], 0., places=14)

    def test_preload_and_force_only_scope(self):
        self.case.pop("contact_W_K")
        self.case["closure_m"][0] = [.002]
        energy = solve(self.case)["energy"]
        self.assertAlmostEqual(energy["total"]["mechanical_change_J"], -.002)
        self.assertAlmostEqual(energy["total"]["imbalance_J"], 0., places=14)
        for key in ("closure_m", "normal_stiffness_N_m", "shear_per_closure"):
            self.case.pop(key)
        energy = solve(dict(self.case, normal_N=[1]))["energy"]
        self.assertFalse(energy["includes_normal_work"])
        self.assertAlmostEqual(energy["total"]["conversion_error_J"], 0., places=14)
        self.assertAlmostEqual(energy["total"]["imbalance_J"], 0., places=14)


class ThermalClosure(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/sliding_feedback.json").read_text())

    def test_sampled_opening(self):
        # For contact duration f in seconds the force triangle has peak
        # 2*f/(f+.002) N and work .001*f²/(f+.002) J. Linear sampled
        # closure reaches zero at f*(1+.1*f²/(f+.002)) = .5.
        from scipy.optimize import brentq
        f = brentq(lambda x: x*(1+.1*x*x/(x+.002))-.5, 0., 1.)
        r = solve(self.case)
        fb = r["thermal_feedback"]
        self.assertEqual(fb["status"], "converged")
        self.assertLessEqual(fb["max_abs_residual_m"][-1], 1e-14)
        self.assertEqual(fb["changed_at_samples"], [[False], [True]])
        self.assertEqual(fb["delta_normal_N"], [[-5.]])
        self.assertAlmostEqual(fb["delta_contact_fraction"][0][0], f-1, places=9)
        self.assertAlmostEqual(fb["replay"]["energy"]["total"]["dissipation_J"],
                               .001*f*f/(f+.002), places=12)
        self.assertAlmostEqual(r["history"][0]["dissipated_J"], .001996)
        self.assertAlmostEqual(fb["replay"]["energy"]["total"]["imbalance_J"], 0., places=14)

    def test_iteration_limit_and_single_pass(self):
        self.case["feedback_iterations"] = 1
        fb = solve(self.case)["thermal_feedback"]
        self.assertEqual(fb["status"], "iteration_limit")
        self.assertGreater(fb["max_abs_residual_m"][0], 1e-6)
        self.case.pop("feedback_tolerance_m")
        replay = solve(self.case)["thermal_feedback"]
        self.assertEqual(replay["status"], "single_replay")
        self.assertEqual(replay["replay"], fb["replay"])
        self.case["thermal_closure_m_K"] = [[0, 0, 0]]
        self.assertEqual(solve(self.case)["thermal_feedback"]["delta_normal_N"], [[0.]])

    def test_signed_cross_node_response(self):
        self.case["network"]["power_W"] = [0, .02, .01]
        self.case["thermal_closure_m_K"] = [[0, 1e-6, -1e-6]]
        fb = solve(self.case)["thermal_feedback"]
        self.assertAlmostEqual(fb["delta_normal_N"][0][0], 1.)
        self.assertEqual(fb["max_abs_residual_m"], [0.])

    def test_invalid_feedback(self):
        for edit in (dict(thermal_closure_m_K=[[1]]), dict(network=None), dict(feedback_iterations=0),
                     dict(feedback_tolerance_m=None), dict(feedback_tolerance_m=-1)):
            with self.assertRaises(ValueError):
                solve(dict(self.case, **edit))
