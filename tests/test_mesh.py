from collections import Counter
from itertools import combinations
from unittest import TestCase
import numpy as np

from os_physics import solve


class Mesh(TestCase):
    def test_volume_adjacency_normals(self):
        size = [.3, .2, .05]
        m = solve(dict(kind="mesh", shape=[3, 2, 2], size_m=size, frame="bench",
                       origin_m=[-.5, 1, .25]))
        x = np.array(m["nodes_m"])
        cells = x[m["tetrahedra"]]
        self.assertEqual(len(cells), 72)
        volumes = np.linalg.det(cells[:, 1:] - cells[:, :1])/6
        np.testing.assert_allclose(volumes, np.prod(size)/72)
        counts = Counter(face for tet in m["tetrahedra"]
                         for face in combinations(sorted(tet), 3))
        for name, triangles in m["faces"].items():
            self.assertEqual(sorted(set(np.ravel(triangles))), m["node_sets"][name])
            a, b, c = x[triangles].transpose(1, 0, 2)
            normals = np.cross(b-a, c-a)/2
            axis = "xyz".index(name[0])
            expected = np.eye(3)[axis] * (1 if name[1] == "+" else -1)
            self.assertTrue(np.all(normals @ expected > 0))
            np.testing.assert_allclose(normals.sum(axis=0), expected*np.prod(size)/size[axis])
            for face in triangles:
                self.assertEqual(counts.pop(tuple(sorted(face))), 1)
        self.assertEqual(set(counts.values()), {2})

    def test_assembly_flux_patch(self):
        for nx in [1, 2]:
            m = solve(dict(kind="mesh", shape=[nx, 1, 1], size_m=[.02, .01, .01], frame="bench"))
            x = np.array(m["nodes_m"])
            structure = {k: m[k] for k in ("nodes_m", "tetrahedra", "frame")}
            structure.update(material_ids=[0]*len(m["tetrahedra"]),
                             materials=[dict(E_Pa=7e10, nu=.25, alpha_per_K=2e-5)],
                             fixed=[3*i+j for i in m["node_sets"]["x-"] for j in range(3)])
            face = m["faces"]["x+"]
            # Equal-area face triangle centroids integrate a uniform 1000 W/m².
            source = dict(frame="bench", source="synthetic", points_m=x[face].mean(axis=1).tolist(),
                          power_W=[.05, .05], total_W=.1)
            r = solve(dict(kind="assembly", structure=structure, absorption=source, triangles=face,
                           fixed_K={i: 300 for i in m["node_sets"]["x-"]},
                           reference_K=300, conductivity_W_mK=[10], observe=m["node_sets"]["x+"]))
            np.testing.assert_allclose(r["temperature_K"], 300+100*x[:, 0], atol=1e-9, rtol=0)
            np.testing.assert_allclose(r["flux_W_m2"], [[-1000, 0, 0]]*(6*nx), atol=1e-8)
            self.assertAlmostEqual(sum(r["sink_W"]), .1)

    def test_invalid(self):
        for shape in [[0, 1, 1], [1, 1], [1., 1, 1]]:
            with self.assertRaisesRegex(ValueError, "shape"):
                solve(dict(kind="mesh", shape=shape, size_m=[1, 1, 1], frame="bench"))
        with self.assertRaisesRegex(ValueError, "spacing"):
            solve(dict(kind="mesh", shape=[2, 1, 1], size_m=[1, 1, 1],
                       origin_m=[1e20, 0, 0], frame="bench"))

    def test_reflections(self):
        for axes in ("x","y","z","xy","xz","yz","xyz"):
            m = solve(dict(kind="mesh", shape=[2,4,2], size_m=[2,4,2], frame="bench", mirror_axes=axes))
            nodes = np.array(m["nodes_m"])
            cells = nodes[m["tetrahedra"]]
            np.testing.assert_allclose(np.linalg.det(cells[:,1:]-cells[:,:1]), 1.)
            counts = Counter(face for tet in m["tetrahedra"] for face in combinations(sorted(tet),3))
            for key, faces in m["faces"].items():
                a,b,c = nodes[faces].transpose(1,0,2)
                sign = 1 if key[1] == "+" else -1
                self.assertTrue(np.all(sign*np.cross(b-a,c-a)[:,"xyz".index(key[0])] > 0))
                for face in faces:
                    self.assertEqual(counts.pop(tuple(sorted(face))), 1)
            self.assertEqual(set(counts.values()), {2})
        with self.assertRaisesRegex(ValueError, "mirror_axes"):
            solve(dict(kind="mesh", shape=[1,2,2], size_m=[1,2,2], frame="bench", mirror_axes="x"))
