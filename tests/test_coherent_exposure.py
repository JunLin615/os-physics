import json
from pathlib import Path
import unittest
import numpy as np
from scipy.integrate import quad

from os_physics.exposure_sampling import coherent


class Coherent(unittest.TestCase):
    def setUp(self):
        self.data = json.loads((Path(__file__).resolve().parents[1]/"studies/coherent_exposure.json").read_text())

    def test_alias(self):
        r = coherent(**self.data)
        self.assertAlmostEqual(r["continuous"]["variance_m2"]*1e18, 1.)
        self.assertAlmostEqual(r["sampled"]["variance_m2"]*1e18, 0.)
        self.assertAlmostEqual(r["sampled"]["cross_m2"]*1e18, -2/3)
        self.data["cosine_m"][1] *= -1
        self.assertAlmostEqual(coherent(**self.data)["sampled"]["variance_m2"]*1e18, 4/3)

    def test_partial_and_offset(self):
        t = np.array([1., 1.02, 1.065, 1.09])
        a,b = 1.003,1.078
        f = np.array([7., 19.])
        self.data.update(frequencies_Hz=f, cosine_m=[2,3], sine_m=[-1,4], times_s=t, window_s=[a,b])
        r = coherent(**self.data)
        def real(x):
            p = 2*np.pi*f*(x-1)
            return np.cos(p) @ [2,3]+np.sin(p) @ [-1,4]
        def sampled(x):
            return np.interp(x,t,list(map(real,t)))
        for key,fn in [("continuous",real), ("sampled",sampled)]:
            mean = quad(fn,a,b,points=t[1:-1])[0]/(b-a)
            var = quad(lambda x:(fn(x)-mean)**2,a,b,points=t[1:-1])[0]/(b-a)
            self.assertAlmostEqual(r[key]["mean_m"], mean)
            self.assertAlmostEqual(r[key]["variance_m2"], var)

    def test_invalid(self):
        with self.assertRaises(ValueError):
            coherent(**dict(self.data, sine_m=[1]))


class Paired(unittest.TestCase):
    def test_false_signal(self):
        from os_physics.exposure_sampling import paired
        data = json.loads((Path(__file__).resolve().parents[1]/"studies/paired_exposure.json").read_text())
        r = paired(**data)
        self.assertAlmostEqual(r["continuous"]["variance_m2"]*1e18, 0.)
        self.assertAlmostEqual(r["sampled"]["mean_m"]*1e9, -1.)
        self.assertAlmostEqual(r["sampled"]["variance_m2"]*1e18, 1/3)

    def test_unequal_windows(self):
        from os_physics.exposure_sampling import paired
        a = dict(times_s=[0,.2,.31,1], window_s=[.1,.7], frequencies_Hz=[4],
                 cosine_m=[1], sine_m=[0])
        b = dict(times_s=[.1,.35,.7,1], window_s=[.2,.95], frequencies_Hz=[3],
                 cosine_m=[0], sine_m=[2])
        result = paired(reference=a, sensor=b, epoch_s=.15)

        def left(t):
            return np.cos(8*np.pi*(np.asarray(t)-.15))

        def right(t):
            return 2*np.sin(6*np.pi*(np.asarray(t)-.15))

        def sampled(x):
            return (np.interp(.2+.75*x, b["times_s"], right(b["times_s"]))
                    -np.interp(.1+.6*x, a["times_s"], left(a["times_s"])))

        def continuous(x):
            return right(.2+.75*x)-left(.1+.6*x)

        for key, fn in (("continuous", continuous), ("sampled", sampled)):
            cuts = [1/6, .35, .2, 2/3]
            mean = quad(fn, 0, 1, points=cuts)[0]
            variance = quad(lambda x: (fn(x)-mean)**2, 0, 1, points=cuts)[0]
            self.assertAlmostEqual(result[key]["mean_m"], mean)
            self.assertAlmostEqual(result[key]["variance_m2"], variance)


class ShortWindow(unittest.TestCase):
    def test_short_and_mixed(self):
        from os_physics.exposure_sampling import paired
        from numpy.polynomial.legendre import leggauss
        f = np.array([0, 1e-7, .04999, .05001, 4.3])
        a = dict(times_s=[-.5,.5], window_s=[-.5,.5], frequencies_Hz=f,
                 cosine_m=np.ones(len(f)), sine_m=np.zeros(len(f)))
        zero = dict(a, frequencies_Hz=[0], cosine_m=[0], sine_m=[0])
        result = paired(reference=zero, sensor=a)["continuous"]
        # Center cos(z)-1 instead of subtracting two nearly equal moments.
        x, w = leggauss(80)
        v = -2*np.sin(np.pi*np.outer(x,f)/2)**2
        v -= (w/2) @ v
        oracle = v.T @ ((w/2)[:, None]*v)
        cov = np.array(result["covariance_m2"])[1:,1:]
        np.testing.assert_allclose(cov, oracle, rtol=1e-9, atol=0)
        self.assertAlmostEqual(cov[1,1]/(np.pi*1e-7)**4, 1/45)


class Cancellation(unittest.TestCase):
    def test_small_residual(self):
        eps = 2.**-32
        data = dict(times_s=[0,.5,1], window_s=[0,1], frequencies_Hz=[1,1],
                    cosine_m=[1,eps-1], sine_m=[0,0])
        r = coherent(**data)
        self.assertAlmostEqual(r["continuous"]["variance_m2"]/eps**2, .5)
        self.assertAlmostEqual(r["sampled"]["variance_m2"]/eps**2, 1/3)
        self.assertAlmostEqual(r["error"]["variance_m2"]/eps**2, -1/6)
        self.assertEqual(len(r["continuous"]["covariance_m2"]), 2)


class Beats(unittest.TestCase):
    def test_near_frequencies(self):
        from os_physics.exposure_sampling import paired
        d = 2.**-38
        t = np.linspace(0, 1, 23)
        left = dict(times_s=t, window_s=[.04,.91], frequencies_Hz=[3],
                    cosine_m=[1], sine_m=[0])
        right = dict(left, frequencies_Hz=[3+d])
        both = dict(left, frequencies_Hz=[3,3+d], cosine_m=[-1,1], sine_m=[0,0])
        # Product identity avoids subtracting near-equal cosines.
        def beat(x):
            return -2*np.sin(np.pi*(6+d)*x)*np.sin(np.pi*d*x)/d

        def linear(x):
            return np.interp(x,t,beat(t))

        for r in [paired(reference=left, sensor=right), coherent(**both)]:
            for key, fn in [('continuous', beat), ('sampled', linear)]:
                def average(g):
                    return quad(g,.04,.91,points=t[1:-1])[0]/.87
                mean = average(fn)
                var = average(lambda x:(fn(x)-mean)**2)
                self.assertAlmostEqual(r[key]['mean_m']/d, mean, places=11)
                self.assertAlmostEqual(r[key]['variance_m2']/d**2, var, places=11)
