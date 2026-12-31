import unittest

import numpy as np
from os_physics import pupil_train


class Mapping(unittest.TestCase):
    def test_welded(self):
        obs = dict(nodes=[3,1,0,2],triangles=[[0,1,2],[1,3,2]])
        mesh = dict(nodes_m=[[0,0,0],[2,0,0],[2,2,0],[0,1,0]])
        hits = [dict(triangle=i) for i in [0,1,0,0]]
        loads,power = pupil_train._deposit(obs,mesh,hits,np.array([[2.,3.],[1.,5.]]))
        np.testing.assert_array_equal(power,[8.,3.])
        self.assertEqual(loads,[dict(faces=[[3,1,0]],inward_W_m2=8.),
                                dict(faces=[[1,2,0]],inward_W_m2=1.5)])
