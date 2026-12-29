import json
from pathlib import Path
import unittest

import numpy as np

from os_physics._strip_inertia import motion
from os_physics.exchanger import solve


class Inertia(unittest.TestCase):
    def test_axial_ramp(self):
        model = dict(nodes_m=[[0,0],[1,0]],elements=[dict(nodes=[0,1], area_m2=1, E_Pa=4,
                     I_m4=1, rho_kg_m3=3)],anchors={
                     "root":dict(point_m=[0,0],tolerance_m=0,fixed_axes=[0,1,2]),
                     "tip":dict(point_m=[1,0],tolerance_m=0,fixed_axes=[1,2])})
        times = np.array([0,.1,.35,1.,1.5])
        static = np.zeros((len(times),2,3))
        static[:,1,0] = .02+.01*np.minimum(times,1)
        result = motion(times,model,static,np.zeros_like(static),source="synthetic",mass_per_s=0,stiffness_s=0)
        # K=4, effective mass=1. Subtract the delayed ramp for the final hold.
        def ramp(t):
            return .01*(t-.5*np.sin(2*t))
        x = .02+ramp(times)-ramp(np.maximum(times-1,0))
        np.testing.assert_allclose(np.array(result["tip_m_rad"])[:,0],x,atol=1e-14)

        np.testing.assert_allclose(result["energy"]["damping_J"],0)
        np.testing.assert_allclose(result["energy"]["imbalance_J"],0,atol=1e-16)
        # Critical damping v(t)=r*(1-(1+2t)*exp(-2t)) under a ramp.
        # Integrate mechanical power and dissipation separately.
        from scipy.integrate import quad
        damped = motion(times,model,static,np.zeros_like(static),source="control",
                        mass_per_s=4,stiffness_s=0)
        def response(t):
            return .01*(1-(1+2*t)*np.exp(-2*t))
        def velocity(t):
            return response(t)-response(max(0.,t-1.))
        for i,(begin,end) in enumerate(zip(times,times[1:])):
            loss = quad(lambda t: 4*velocity(t)**2,begin,end)[0]
            work = quad(lambda t: 4*(.02+.01*min(t,1))*velocity(t),begin,end)[0]
            self.assertAlmostEqual(damped["energy"]["damping_J"][i],loss,places=13)
            self.assertAlmostEqual(damped["energy"]["work_J"][i],work,places=13)
        # Fixed row includes consistent off-diagonal inertia. Here M01=.5,
        # K01=-4, M11=1. Static thermal force is self-equilibrated.
        offset = np.array(damped["minus_static_m_rad"])[:,0]
        root = np.array(damped["supports"][0]["reaction_N_Nm"])[:,0]
        np.testing.assert_allclose(root,-6*offset,atol=1e-14)

    def test_steady_damped(self):
        case = json.loads((Path(__file__).parents[1]/"studies/wall_strip.json").read_text())
        case.update(cells=2,axial_reference_tolerance=None)
        initial = solve(**case)["solution"]["temperature_K"]
        case.update(startup=dict(initial_K=initial,times_s=[0,.001,.01,.1],
                      source="test",hot_J_K=1,cold_J_K=2,wall_J_K=42,
                      inertia=dict(source="synthetic",mass_per_s=1,stiffness_s=1e-6)))
        output = solve(**case)["startup"]["inertia"]
        np.testing.assert_allclose(output["minus_static_m_rad"],0.,atol=1e-12)
        case["startup"]["inertia"]["mass_per_s"] = -1
        with self.assertRaisesRegex(ValueError,"Rayleigh"):
            solve(**case)

    def test_cubic_fibres(self):
        from os_physics._strip_inertia import _fibres
        x = np.array([0., .2, .5])
        # u = 0.001 x and v = 0.002 x^3, hence curvature 0.012 x.
        delta = np.column_stack((.001*x, .002*x**3, .006*x**2))[None,:,:]
        model = dict(nodes_m=[[i,0] for i in x], elements=[dict(E_Pa=1e9)]*2)
        static = np.zeros((1,2,2,3))
        static[0,0,1,1] = 1e6
        stats = _fibres([0], model,delta,[-.01,0,.01],static)
        self.assertAlmostEqual(stats["minimum"]["normal_Pa"],940000)
        self.assertEqual(stats["minimum"]["x_m"],.5)
        self.assertEqual(stats["maximum"]["y_m"],0)
        self.assertEqual(stats["maximum"]["cell"],0)
        self.assertAlmostEqual(stats["maximum"]["normal_Pa"],2e6)

    def test_transverse_mass(self):
        from os_physics._strip_inertia import _added_mass
        # A linear rigid rotation field integrated on the second half only.
        model = dict(nodes_m=[[0,0],[.5,0],[1,0]])
        matrix,total = _added_mass(model,[0,2])
        self.assertEqual(total,1.)
        field = np.array([4,0,1,4,.5,1,4,1,1])
        self.assertAlmostEqual(field@matrix@field,2*(1-.5**3)/3)
        self.assertFalse(matrix[::3].any())
        for invalid in ([1],-1,[1,-1]):
            with self.assertRaisesRegex(ValueError,"transverse_kg_m"):
                _added_mass(model,invalid)

    def test_wet_frequency(self):
        case = json.loads((Path(__file__).parents[1]/"studies/wall_strip.json").read_text())
        inertia = dict(source="synthetic",mass_per_s=0,stiffness_s=0)
        case.update(cells=4,axial_reference_tolerance=None,
                    startup=dict(initial_K=310,times_s=[0,.002,.01,.02],
                                 source="test",hot_J_K=1,cold_J_K=2,wall_J_K=42,
                                 inertia=inertia))
        dry = solve(**case)["startup"]
        inertia["transverse_kg_m"] = 7900*.012*.003
        wet = solve(**case)["startup"]
        self.assertEqual(wet["strip_history"],dry["strip_history"])
        self.assertAlmostEqual(dry["inertia"]["frequencies_Hz"][0]/
                               wet["inertia"]["frequencies_Hz"][0],np.sqrt(2),places=7)
        self.assertGreater(max(wet["inertia"]["added_mass"]["kinetic_J"]),0)
        for part,total in zip(wet["inertia"]["added_mass"]["kinetic_J"],
                              wet["inertia"]["energy"]["kinetic_J"]):
            self.assertLessEqual(part,total+1e-17)
