from unittest import TestCase
import numpy as np
from os_physics import _sparse, solve


class Sparse(TestCase):
    def test_scaled_operator(self):
        indices = [[0,1],[1,2]]
        blocks = [[[2,-1],[-1,2]], [[3,-2],[-2,3]]]
        A = _sparse.matrix(indices,blocks,3)
        dense = np.array([[2,-1,0],[-1,5,-2],[0,-2,3]])
        np.testing.assert_equal(A.toarray(), dense)
        rhs = np.array([1.,2.,3.])
        np.testing.assert_allclose(_sparse.factor(A, "singular")(rhs), np.linalg.solve(dense,rhs))

    def test_floating_component(self):
        nodes = [[0,0,0],[1,0,0],[0,1,0],[0,0,1]]
        case = dict(kind="solid", frame="bench", nodes_m=nodes+[[x+3,y,z] for x,y,z in nodes],
                    tetrahedra=[[0,1,2,3],[4,5,6,7]], materials=[dict(E_Pa=1e9,nu=.25)],
                    fixed=list(range(12)),material_ids=[0,0])
        for order in (1,2):
            with self.assertRaisesRegex(ValueError,"rigid"):
                solve(dict(case, order=order))
