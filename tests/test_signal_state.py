from copy import deepcopy
import unittest

from os_physics import ensemble, examples


class SignalState(unittest.TestCase):
    def test_loss_and_missing_are_different(self):
        job = examples.load("analysis/signal_loss")
        result = ensemble.solve(**job)["signals"]
        self.assertEqual(result["evidence_probability"], .8)
        self.assertIsNone(result["samples"][1]["samples/1"]["value"])
        self.assertIsNone(result["channels"]["samples/1"]["posterior"]["mean_given_detection"])
        gate = result["channels"]["exposures/0"]
        self.assertAlmostEqual(gate["posterior"]["detected_probability"], 3/8)
        self.assertAlmostEqual(gate["posterior"]["brier"], (5/8)**2)
        job["signals"]["samples/1"]["observed"] = "missing"
        prior = ensemble.solve(**job)["signals"]
        self.assertEqual(prior["probabilities"], [.2, .3, .5])
        job["signals"]["samples/2"]["observed"] = "lost"
        impossible = ensemble.solve(**job)["signals"]
        self.assertEqual(impossible["status"], "incompatible")
        self.assertIsNone(impossible["probabilities"])

    def test_predicted_recovery_uses_baseline_labels(self):
        job = examples.load("analysis/signal_loss")
        other = deepcopy(job["model"])
        other["spot"]["far"]["responsivity_A_W"] = .7
        job["comparison"] = dict(model=other, criteria={"samples/1/far/current_A":
                                  dict(target=.002, limit=.001, tie=0)})
        report = ensemble.solve(**job)["signals"]["channels"]["samples/1"]
        self.assertAlmostEqual(report["paired"]["recovered_probability"], 1.)
        self.assertAlmostEqual(report["paired"]["dropped_probability"], 0.)
        job["signals"]["samples/1"]["value"] = "far/current_A"
        with self.assertRaisesRegex(ValueError, "null value"):
            ensemble.solve(**job)

    def test_noisy_joint(self):
        import math
        job = examples.load("analysis/signal_joint")
        job["comparison"] = dict(model=deepcopy(job["model"]), criteria={
            "samples/1/far/current_A": dict(target=.00153, limit=.00001, tie=0)})
        r = ensemble.solve(**job)
        expected = [.2*.2*.8, .3*.9*.1, .5*.9*.1*math.exp(-2)]
        weights = [w/sum(expected) for w in expected]
        self.assertEqual(r["selection"]["conditioning"]["probabilities"], r["signals"]["probabilities"])
        for got, ref in zip(r["signals"]["probabilities"], weights):
            self.assertAlmostEqual(got, ref)
        p = .8*sum(weights[:2])+.1*weights[2]
        held = r["signals"]["channels"]["exposures/0"]["posterior"]
        self.assertAlmostEqual(held["reported_probability"], p)
        self.assertAlmostEqual(held["brier"], (1-p)**2)
        self.assertAlmostEqual(r["comparison"]["effects"][0]["conditional"]["exceed_b"], 1-weights[0])

    def test_labels_before_underflow(self):
        job = examples.load("analysis/signal_joint")
        job["signals"]["samples/1"].update(false_positive=0, false_negative=0)
        job["selection"]["channels"]["meter"]["sigma"] = 1e-8
        with self.assertRaisesRegex(ValueError, "incompatible joint"):
            ensemble.solve(**job)
        job["signal_rounds"][0] = {}
        job["selection"]["rounds"] = [{"meter": .00147}]*2
        self.assertEqual(ensemble.solve(**job)["signals"]["probabilities"], [1., 0., 0.])
        job["signal_rounds"][0] = {"exposures/0": "lost"}
        with self.assertRaisesRegex(ValueError, "exclude holdout"):
            ensemble.solve(**job)
        job["signal_rounds"].pop()
        with self.assertRaisesRegex(ValueError, "align"):
            ensemble.solve(**job)

    def test_shared_gate(self):
        import math
        job = examples.load("analysis/signal_gate")
        r = ensemble.solve(**job)["signals"]
        first = [.25+.75*.2*.2, .25+.75*.9*.2, .25+.75*.9*.2]
        terms = [.2*first[0]*.75*.8, .3*first[1]*.75*.1, .5*first[2]*.75*.1]
        self.assertAlmostEqual(r["evidence_probability"], sum(terms))
        terms[-1] *= math.exp(-2)
        weights = [t/sum(terms) for t in terms]
        active = sum(w*(p-.25)/p for w,p in zip(weights, first))
        self.assertAlmostEqual(r["gate_enable_posterior"][0]["trigger"], active)
        self.assertAlmostEqual(r["gate_enable_posterior"][1]["trigger"], 1.)
        future = .75*(.8*sum(weights[:2])+.1*weights[-1])
        self.assertAlmostEqual(r["channels"]["exposures/0"]["posterior"]["brier"], (1-future)**2)
        job["signals"]["samples/2"]["gate"]["enable_probability"] = .6
        with self.assertRaisesRegex(ValueError, "consistent named gate"):
            ensemble.solve(**job)

    def test_disabled_and_independent_gates(self):
        from os_physics._signal_state import likelihood
        import math
        rows = [dict(a=dict(detected=True), b=dict(detected=True))]
        specs = {k: dict(gate=dict(name=k, enable_probability=.5)) for k in "ab"}
        self.assertAlmostEqual(likelihood(specs, rows, [dict(a="lost", b="lost")])[0], math.log(.25))
        specs["a"]["gate"]["enable_probability"] = 0
        self.assertEqual(likelihood(specs, rows, [dict(a="detected")])[0], -math.inf)
        self.assertEqual(likelihood(specs, rows, [dict(a="missing")])[0], 0.)

    def test_verified_controls(self):
        job = examples.load("analysis/signal_controls")
        report = ensemble.solve(**job)
        self.assertEqual(report["signals"], examples.solve("analysis/signal_gate")["signals"])
        row = report["label_calibration"]["samples/1"]
        self.assertEqual(row["false_positive"]["posterior"], [2,18])
        self.assertAlmostEqual(row["false_negative"]["holdout"]["brier"], .52)
        self.assertFalse(row["false_negative"]["holdout"]["covered"])
        self.assertNotIn("false_positive", job["signals"]["samples/1"])
        job["label_controls"]["samples/1"]["false_positive"]["holdout"] = [9,1]
        self.assertEqual(ensemble.solve(**job)["signals"], report["signals"])
        job["signals"]["samples/1"]["false_positive"] = .5
        with self.assertRaisesRegex(ValueError, "fixed rates"):
            ensemble.solve(**job)

    def test_uniform_predictive(self):
        import math
        spec = dict(prior=[1,1], train=[0,1], holdout=[2,0])
        controls = dict(a=dict(source="synthetic", coverage=.9, false_positive=spec, false_negative=spec))
        result = ensemble.calibrate_labels(dict(a={}), controls)["calibration"]["a"]
        # Integral of p² against 2(1-p) from 0 to 1.
        self.assertAlmostEqual(result["false_positive"]["holdout"]["log_probability"], math.log(1/6))
        spec["train"] = [1,-1]
        with self.assertRaisesRegex(ValueError, "counts"):
            ensemble.calibrate_labels(dict(a={}), controls)

    def test_persistent_trigger_with_beta_rates(self):
        job = examples.load("analysis/signal_controls")
        job["gate_persistence"] = {"trigger": .6}
        r = ensemble.solve(**job)["signals"]
        # First round off then on, or both on. A lost/detected sequence
        # on the same channel integrates E[p(1-p)] = a*b/(20*21).
        def mass(a, b, detected):
            off = .25*.3*detected
            on = .75*.9*.2*a*b/(20*21)
            return off+on, on

        hit, hit_on = mass(4, 16, .8)
        lost, lost_on = mass(2, 18, .1)
        self.assertAlmostEqual(r["evidence_probability"], .2*hit+.8*lost)
        w = r["probabilities"][0]
        self.assertAlmostEqual(r["gate_enable_posterior"][0]["trigger"],
                               w*hit_on/hit+(1-w)*lost_on/lost)
        held = r["channels"]["exposures/0"]["posterior"]
        p = held["detected_probability"]
        self.assertAlmostEqual(held["reported_probability"], .9*(.8*p+.1*(1-p)))
        job["label_controls"]["samples/1"]["false_negative"]["holdout"] = [0, 10]
        self.assertEqual(ensemble.solve(**job)["signals"], r)

    def test_gate_limits(self):
        job = examples.load("analysis/signal_gate")
        independent = ensemble.solve(**job)["signals"]
        job["gate_persistence"] = {}
        r = ensemble.solve(**job)["signals"]
        self.assertAlmostEqual(r["evidence_probability"], independent["evidence_probability"])
        job["gate_persistence"] = {"trigger": 1.}
        r = ensemble.solve(**job)["signals"]
        for row in r["gate_enable_posterior"]:
            self.assertAlmostEqual(row["trigger"], 1.)
        job["gate_persistence"] = {"unknown": .5}
        with self.assertRaisesRegex(ValueError, "persistence"):
            ensemble.solve(**job)

    def test_repeat_error_forecast(self):
        from os_physics._signal_history import integrate
        import math
        rows = [dict(x=dict(detected=True))]
        fit = dict(x={k: dict(posterior=[1, 2]) for k in ("false_positive", "false_negative")})
        score, gates, future = integrate(dict(x={}), rows, [dict(x="lost")]*2, fit, {})
        self.assertAlmostEqual(score[0], math.log(1/6))
        self.assertEqual(gates, [])
        self.assertAlmostEqual(future["x"][0, 1], 2/5)
        self.assertAlmostEqual(future["x"][0, 0], 1/3)

    def test_consecutive_forecast(self):
        job = examples.load("analysis/signal_controls")
        job["gate_persistence"] = {"trigger": .6}
        key = "exposures/0"
        p = ensemble.solve(**job)["signals"]["channels"][key]["posterior"]
        hit = p["detected_probability"]
        # Last gate on. Both additional gates must be on and the same
        # beta rate applies twice, even for a physically lost draw.
        exact = .9**2*(hit*16*17+(1-hit)*2*3)/(20*21)
        r = ensemble.signal_deadline(job, key, 5, 2, holdout=["lost"]*5)
        self.assertAlmostEqual(r["first_probability"][1], exact)
        self.assertAlmostEqual(r["by_deadline"]+r["no_run_probability"], 1.)
        self.assertAlmostEqual(r["holdout"]["brier"], r["by_deadline"]**2)
        alt = ensemble.signal_deadline(job, key, 5, 2, holdout=["detected"]*5)
        self.assertEqual(alt["holdout"]["first_cycle"], 2)
        self.assertEqual(alt["first_probability"], r["first_probability"])
        loss = ensemble.signal_deadline(job, key, 1, 1, label="lost")
        self.assertAlmostEqual(loss["no_run_probability"], p["reported_probability"])

    def test_deadline_fixed_gate(self):
        job = examples.load("analysis/signal_gate")
        job["gate_persistence"] = {"trigger": 1.}
        key = "samples/1"
        r = ensemble.signal_deadline(job, key, 3, 2)
        w = ensemble.solve(**job)["signals"]["probabilities"][0]
        self.assertAlmostEqual(r["by_deadline"], w*.8**2*1.2+(1-w)*.1**2*1.9)
        with self.assertRaisesRegex(ValueError, "holdout"):
            ensemble.signal_deadline(job, key, 3, 2, holdout=["lost"])

    def test_changing_truth(self):
        job = examples.load("analysis/signal_controls")
        job["gate_persistence"] = {"trigger": 1.}
        key = "exposures/0"
        paths = [[True, False, True] for _ in job["samples"]]
        r = ensemble.signal_deadline(job, key, 3, 3, future_truth=paths)
        # With the trigger known on, the first and third use the same
        # sensitivity, independent of the intervening false positive.
        self.assertAlmostEqual(r["by_deadline"], 16*17/(20*21)*.1)
        with self.assertRaisesRegex(ValueError, "future_truth"):
            ensemble.signal_deadline(job, key, 3, 3, future_truth=[[1,0,1]])

    def test_direct_gate_controls(self):
        # P(on|off)=3/10, P(off|on)=1/10 with independent two-state trials.
        train = ([[False,False]]*7+[[False,True]]*3+[[True,False]]+[[True,True]]*9)
        fit = ensemble.calibrate_gate(source="synthetic", train=train,
                                      holdout=[[False,True,True]])
        self.assertAlmostEqual(fit["enable_probability"], .75)
        self.assertAlmostEqual(fit["persistence"], .6)
        self.assertEqual(fit["train"]["count"], 20)
        self.assertAlmostEqual(fit["holdout"]["brier"], .25)
        alt = ensemble.calibrate_gate(source="synthetic", train=train, holdout=[[True,False]])
        self.assertEqual(fit["next_on"], alt["next_on"])

    def test_gate_boundaries(self):
        fit = ensemble.calibrate_gate(source="synthetic", train=[[True,False,True,False]])
        self.assertEqual(fit["persistence"], 0.)
        self.assertAlmostEqual(fit["enable_probability"], 1/3)
        fit = ensemble.calibrate_gate(source="synthetic", train=[[False,True,True]],
                                      holdout=[[True,False]])
        self.assertEqual(fit["holdout"]["impossible"], 1)
        self.assertIsNone(fit["holdout"]["log_probability"])
        for data in ([[False,True]], [[True,True],[False,False]], [[1,0,1]]):
            with self.assertRaises(ValueError):
                ensemble.calibrate_gate(source="synthetic", train=data)

    def test_switch_history_updates_both_rates(self):
        job = examples.load("analysis/signal_controls")
        key = "samples/1"
        job.update(gate_persistence={"trigger": 1.},
                   history_truth=[{key:[True, False]} for _ in job["samples"]])
        info = ensemble.solve(**job)["signals"]
        # Both rounds enabled. One false negative, then one false positive.
        self.assertAlmostEqual(info["evidence_probability"], .75*.2*.2*.1)
        future = [[True,False] for _ in job["samples"]]
        r = ensemble.signal_deadline(job, key, 2, 2, future_truth=future)
        self.assertAlmostEqual(r["by_deadline"], 16/21*3/21)
        job["history_truth"][0][key] = [1,0]
        with self.assertRaisesRegex(ValueError, "history_truth"):
            ensemble.solve(**job)

    def test_draw_specific_history(self):
        job = examples.load("analysis/signal_gate")
        job.update(gate_persistence={"trigger": 1.},
                   history_truth=[{"samples/1":[False, flag]} for flag in [True,False,False]])
        info = ensemble.solve(**job)["signals"]
        self.assertAlmostEqual(info["probabilities"][0]/info["probabilities"][1],
                               .2*.8/(.3*.1))

    def test_gate_mixture(self):
        job = examples.load("analysis/signal_controls")
        job["signal_rounds"][0] = {}
        job["history_truth"] = [{"samples/1":[True,True]} for _ in job["samples"]]
        args = dict(source="synthetic", train=[[False,True,False]],
                    candidates=[dict(probability=.5, enable_probability=p, persistence=0.)
                                for p in (.25,.75)], future_truth=[[True] for _ in job["samples"]])
        r = ensemble.gate_deadline(job, "samples/1", 1, 1, holdout=["lost"], **args)
        # Equal direct-control likelihoods. A historical detection updates both
        # gate odds and sensitivity, independently of the numeric meter.
        self.assertAlmostEqual(r["candidates"][1]["posterior"], .75)
        self.assertAlmostEqual(r["by_deadline"], (.25**2+.75**2)*17/21)
        self.assertAlmostEqual(r["between_gate_std"], (.25*.75)**.5*.5*17/21)
        self.assertAlmostEqual(r["holdout"]["brier"], r["by_deadline"]**2)
        self.assertEqual(r["first_probability"], ensemble.gate_deadline(
            job, "samples/1", 1, 1, holdout=["detected"], **args)["first_probability"])
        self.assertNotIn("gate_persistence", job)


class PairedHistory(unittest.TestCase):
    def test_shared_gate_and_draws(self):
        job = examples.load("analysis/signal_controls")
        other = deepcopy(job["model"])
        other["spot"]["power_W"] = [.002,.004,.002]
        job["comparison"] = dict(model=other)
        key = "samples/1"
        spec = dict(source="synthetic", train=[[False,True,False]],
                    candidates=[dict(probability=.5, enable_probability=p, persistence=.5)
                                for p in (.25,.75)])
        r = ensemble.paired_gate_deadline(job, key, 2,
                history_paths={key:["samples/0",key]}, future_paths=["samples/2",key],
                holdouts={"alternative":["lost","detected"]}, **spec)
        self.assertEqual(r["history_truth"][1][key], [True,False])
        self.assertEqual(r["future_truth"], [[True,True],[True,False],[True,False]])
        self.assertEqual(r["alternative_truth"], [[True,True]]*3)
        self.assertGreater(r["delta_by_deadline"], 0)
        for a,b in zip(r["baseline"]["candidates"], r["alternative"]["candidates"]):
            self.assertEqual(a["posterior"], b["posterior"])
        manual = ensemble.gate_deadline(dict(job, history_truth=r["history_truth"],
                comparison=dict(model=other, criteria={"samples/1/far/current_A":
                    dict(target=.002,limit=.001,tie=0)})), key, 2, 2,
                future_truth=r["future_truth"], **spec)
        self.assertEqual(r["baseline"], manual)
        self.assertAlmostEqual(r["alternative"]["holdout"]["brier"], r["alternative"]["by_deadline"]**2)
        self.assertNotIn("history_truth", job)

    def test_physical_draws_once_per_design(self):
        from unittest.mock import patch
        from os_physics import project
        job = examples.load("analysis/signal_controls")
        job["comparison"] = dict(model=deepcopy(job["model"]))
        key = "samples/1"
        spec = dict(source="synthetic", train=[[False,True,False]],
                    candidates=[dict(probability=.25, enable_probability=p, persistence=.5)
                                for p in (.1,.25,.75,.9)],
                    history_paths={key:["samples/0",key]}, future_paths=["samples/2",key])
        with patch.object(project, "run", wraps=project.run) as run:
            first = ensemble.paired_gate_deadline(job, key, 2, **spec)
            self.assertEqual(run.call_count, 2*len(job["samples"]))
            self.assertEqual(first["delta_by_deadline"], 0.)
            job["comparison"]["model"]["spot"]["power_W"] = [.002,.004,.002]
            second = ensemble.paired_gate_deadline(job, key, 2, **spec)
            self.assertEqual(run.call_count, 4*len(job["samples"]))
            self.assertGreater(second["delta_by_deadline"], 0.)
