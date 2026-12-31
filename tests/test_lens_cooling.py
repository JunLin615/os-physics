import unittest

import numpy as np

from os_physics import instrument, lens_cooling
if __package__:
    from . import test_mirror_reentry as reference
else:
    import test_mirror_reentry as reference


class Jacket(unittest.TestCase):
    def test_coupled_pressure_reversal(self):
        setup = reference.JointTransient()
        setup.setUp()
        case, job = setup.case, setup.options
        case["refraction"].update(absorption_per_m=100., return_orders=1, mirror_bounces=1)
        mirror = job["mirror"]
        mirror["nodes_m"].append([.01,.01,.02])
        mirror["tetrahedra"].append([1,2,3,4])
        mirror["materials"].append(dict(E_Pa=90e9, nu=.2, alpha_per_K=1e-5))
        mirror["material_ids"].append(1)
        n = setup.n+1
        job["network"].update(links=[[0,n,.01],[5,n+1,.03]], initial_K=[300.]*(n+2),
                              capacity_J_K=[.02]*(n+2))
        law = dict(temperature_K=[280.,320.], segment_resistance_Pa_s_m3=[[7e9,3e9],[6e9,4e9]])
        branch = dict(a="a", b="b", nodes=[n,n+1], law=law, inertance_Pa_s2_m3=1e9,
                      pump=dict(head_Pa=[50.,0.,0.], curve_Pa_s2_m6=0., drive_efficiency=.8),
                      heat_to_segments=dict(pump=[1.,0.], resistance=[.5,.5]))
        cooling = dict(ports=dict(a=dict(pressure_Pa=0., temperature_K=299.),
                                  b=dict(pressure_Pa=[0.,0.,100.], temperature_K=298.)),
                       branches=[branch], heat_capacity_J_m3K=4e6, source="synthetic", tolerance_K=1e-10)
        out = instrument.mirror_transient(case, cooling=cooling, auxiliary_nodes=2, times_s=[0,1,3,4],
                                          launch_scale=[1,0,0], **job)
        q0 = 0.
        state = np.full(4,300.)
        for dt, head, supply, row in zip([1.,2.,1.], [50.,0.,-100.], [299.,299.,298.], out["steps"]):
            actual = np.asarray(row["thermal"]["temperature_K"])[[0,5,n,n+1]]
            resistance = 1e10-1e8*(actual[2]-300)-5e7*(actual[3]-300)
            q = (head+q0*1e9/dt)/(resistance+1e9/dt)
            jacket = row["cooling"]
            self.assertAlmostEqual(q, jacket["network"]["flow_m3_s"][0][0], delta=1e-19)
            rate = 4e6*abs(q)
            start, end = (2,3) if q > 0 else (3,2)
            load = np.asarray(row["retraced_W"])[[0,5,n,n+1]]
            load[2:] += .5*resistance*q*q
            load[2] += .25*max(head,0.)*q
            matrix = np.array([[.01,0,-.01,0],[0,.03,0,-.03],
                               [-.01,0,.01+rate,0],[0,-.03,0,.03+rate]])
            matrix[end,start] -= rate
            load[start] += rate*supply
            state = np.linalg.solve(matrix+np.eye(4)*.02/dt, state*.02/dt+load)
            np.testing.assert_allclose(actual, state, rtol=0., atol=1e-8)
            energy = row["thermal"]["intervals"][0]
            self.assertAlmostEqual(energy["stored_J"]+dt*rate*(state[end]-supply),
                                   row["absorbed_J"]+jacket["deposited_J"], places=9)
            q0 = q
        self.assertEqual(branch["nodes"], [n,n+1])

    def test_mixing_and_bounds(self):
        net = dict(initial_K=[300.]*3, capacity_J_K=[1.]*3, links=[], times_s=[0,1])
        ports = dict(a=dict(pressure_Pa=2., temperature_K=302.),
                     b=dict(pressure_Pa=3., temperature_K=306.),
                     c=dict(pressure_Pa=-2., temperature_K=290.))
        branches = [dict(a=a, b=b, nodes=[i], resistance_Pa_s_m3=1.)
                    for i, (a,b) in enumerate([("a","j"),("b","j"),("j","c")])]
        args = dict(ports=ports, branches=branches, heat_capacity_J_m3K=1., source="toy", tolerance_K=1e-10)
        heat, report = lens_cooling.solve(net, [0.]*3, 0, **args)
        # Pressure at j is 1. Inflows 1 and 2 leave the first cells at 301 and 304 K.
        np.testing.assert_allclose(heat["temperature_K"], [301.,304.,302.25])
        self.assertAlmostEqual(report["junction_residual_W"]["j"], 0.)
        with self.assertRaisesRegex(ValueError, "unresolved"):
            lens_cooling.solve(net, [0.]*3, 0, max_iterations=1, **args)
        with self.assertRaisesRegex(ValueError, "auxiliary"):
            lens_cooling.solve(net, [0.]*3, 1, **args)
        branches[1].pop("resistance_Pa_s_m3")
        branches[1]["law"] = dict(temperature_K=[299.,303.], segment_resistance_Pa_s_m3=[[1.,1.]])
        with self.assertRaisesRegex(ValueError, "outside"):
            lens_cooling.solve(net, [0.]*3, 0, **dict(args, tolerance_K=10.))

    def test_closed_return(self):
        # Two branches and a stirred tank. Reverse the circulation by
        # alternating pumps, then hold while heat still enters branch zero.
        net = dict(times_s=[0,2], initial_K=[306.,300.,299.], capacity_J_K=[1.,2.,5.],
                   path_energy=True, extra_power_W=[[.25,0.,0.]])
        circuit = dict(ports=dict(tank=dict(pressure_Pa=0.)), return_nodes={"tank":2},
                       heat_capacity_J_m3K=1., tolerance_K=1e-11, source="synthetic",
                       flow_times_s=[0,.25,1.,2.],
                       branches=[dict(a=a, b=b, nodes=[i], resistance_Pa_s_m3=1.,
                                      pump=dict(head_Pa=head, curve_Pa_s2_m6=0.))
                                 for i,(a,b,head) in enumerate([("tank","j",[2,0,0]),
                                                               ("tank","j",[0,2,0])])])
        heat, jacket = lens_cooling.solve(net, [.75,0.,0.], 0, **circuit)
        state = np.array(net["initial_K"])
        self.assertEqual(heat["times_s"], circuit["flow_times_s"])
        self.assertEqual(len(heat["intervals"]), 3)
        for dt, q, T, r, energy in zip([.25,.75,1.], [1.,-1.,0.], heat["history_K"][1:],
                                       jacket["substeps"], heat["intervals"]):
            self.assertAlmostEqual(r["network"]["flow_m3_s"][0][0], q)
            previous = state
            m = np.diag(net["capacity_J_K"])/dt
            advection = abs(q)*(np.eye(3)-np.roll(np.eye(3), int(q), axis=0))
            state = np.linalg.solve(m+advection, m@previous+[1.,0.,0.])
            np.testing.assert_allclose(state, T, atol=1e-10, rtol=0.)
            tank = r["returns"]["tank"]
            self.assertAlmostEqual(tank["stored_J"], 5*(state[2]-previous[2]), places=10)
            self.assertAlmostEqual(tank["advected_J"], tank["stored_J"], places=10)
            self.assertAlmostEqual(r["junction_residual_W"]["tank"], 0., places=10)
            self.assertAlmostEqual(energy["stored_J"], dt, places=10)
            self.assertAlmostEqual(energy["paths"]["stored_J"][2], tank["stored_J"])
        for invalid in [dict(return_nodes={"tank":0}), dict(return_nodes={"absent":2}),
                        dict(flow_times_s=[0,1,1,2]), dict(flow_times_s=[0,1,3])]:
            with self.assertRaises(ValueError):
                lens_cooling.solve(net, [0.]*3, 0, **dict(circuit, **invalid))

    def test_unsynchronised_commands(self):
        from os_physics import examples
        job = examples.load("analysis/mirror_transient")
        job["cooling"]["flow_times_s"] = [0,.25,2.,4.]
        result = instrument.mirror_transient(**job)
        q = 0.
        for step, indices in zip(result["steps"], [[0,1],[1,2],[2]]):
            rows = step["cooling"]["substeps"]
            self.assertEqual([r["command_index"] for r in rows], indices)
            self.assertEqual(len(step["thermal"]["intervals"]), len(rows))
            self.assertAlmostEqual(sum(r["input_J"] for r in step["thermal"]["intervals"]),
                                   step["applied_J"]+step["cooling"]["deposited_J"])
            for row in rows:
                dt = row["end_s"]-row["start_s"]
                head = [50.,0.,-100.][row["command_index"]]
                q = (head+q*1e9/dt)/(row["resistance_Pa_s_m3"][0]+1e9/dt)
                self.assertAlmostEqual(q, row["network"]["flow_m3_s"][0][0], delta=1e-19)
