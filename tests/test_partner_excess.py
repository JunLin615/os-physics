from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.shoe_partner_excess import gains, sensitivity


class Excess(unittest.TestCase):
    def test_partial_clip(self):
        def state(n):
            return (np.array([0.,-1.]),np.array([[1.,2.],[1.,-1.]]),
                    np.tile([[0.,1.],[1.,-1.],[1.,0.],[0.,0.],[1.,0.]],(n,1)))
        chord = dict(cap_Pa=[2.,2.],interval=[0.,1.],change_Pa=[1.,0.],stiffness_Pa_m=1.)
        def piece(work):
            return dict(shoe_J=3.,work_J_m2=work,chord=chord)
        # Four J deposited. Capacity 2 J/m², reported 4 J/m².
        result = sensitivity([[state(2)],[state(1)]],
                             [(0,1.,piece(4.)),(1,1.,piece(2.))])
        self.assertEqual(result["removed_J"][0][1],2)
        self.assertEqual(result["removed_J"][1],[0,0])
        self.assertEqual(result["stored_upper_J"],[2,2])
        self.assertEqual(result["local_upper_K"],[[4,6,2,0]]*2)
        with self.assertRaises(ValueError):
            sensitivity([[state(1)]],[(-1,1.,piece(4.))])

    def test_growth_and_signed_weights(self):
        z = np.array([.25,-.25])
        u = np.array([[.1,-.4],[-.2,.2]])
        f = np.tile([.3,.5],(5,1))
        upper = gains((z,u,f))
        self.assertEqual(upper[0,0],(Q(.1)*Q(.3)+Q(.4)*Q(.5))*4/3)
        for t in np.linspace(0,1,17):
            self.assertLess(abs((u*np.exp(z*t))@f.T).max(),float(upper[0,0]))
