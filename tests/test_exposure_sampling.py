import unittest
import numpy as np
from scipy.integrate import quad
from benchmarks.patch_sampling import study
from os_physics.exposure_sampling import audit


class Sampling(unittest.TestCase):
    def test_alias(self):
        row = study(1)
        self.assertAlmostEqual(row["mean_nm"], 2.)
        self.assertAlmostEqual(row["std_nm"], 0.)
        self.assertAlmostEqual(row["sampling"]["worst_mean_error"], 1.)
        np.testing.assert_allclose(row["sampling"]["variance_error_range"], [-.5,-.5])

    def test_two_samples(self):
        row = study(2)
        self.assertAlmostEqual(row["std_nm"], 2/np.sqrt(3))
        np.testing.assert_allclose(row["sampling"]["variance_error_range"], [-.5,-1/6])

    def test_partial(self):
        t = [0, .01, .06, .09]
        a,b = .003,.07
        row, = audit(t, [a,b], [17])
        def integrate(fn):
            return quad(fn, a,b,points=t[1:-1])[0]/(b-a)
        def errors(phase):
            def real(x):
                return np.cos(34*np.pi*x+phase)
            y = real(np.array(t))
            def sample(x):
                return np.interp(x,t,y)
            def variance(fn):
                return integrate(lambda x: fn(x)**2)-integrate(fn)**2
            return integrate(sample)-integrate(real), variance(sample)-variance(real)
        (m,x),(n,y),(_,z) = map(errors, [0,np.pi/2,np.pi/4])
        off = z-(x+y)/2
        self.assertAlmostEqual(row["worst_mean_error"], np.hypot(m,n))
        np.testing.assert_allclose(row["variance_error_range"], np.linalg.eigvalsh([[x,off],[off,y]]))

    def test_bad(self):
        for f in ([], [np.nan], [-1]):
            with self.assertRaises(ValueError):
                audit([0,1], [0,1], f)
