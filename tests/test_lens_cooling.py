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
