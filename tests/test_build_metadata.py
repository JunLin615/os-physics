from types import SimpleNamespace
import unittest

from os_physics.project import _environment, _linear_algebra_build


class Build(unittest.TestCase):
    def test_minimal(self):
        deps = dict(blas=dict(name="scipy-openblas", version="0.3.31.dev", prefix="/private"),
                    lapack=dict(name="LAPACK", version="3.12.1+private"))
        module = SimpleNamespace(__config__=SimpleNamespace(CONFIG={"Build Dependencies":deps}))
        self.assertEqual(_linear_algebra_build(module),
                         dict(blas=dict(name="scipy-openblas", version="0.3.31.dev"),
                              lapack=dict(name="lapack", version=None)))
        deps.update(blas=dict(name="private", version="1"), lapack=[])
        self.assertEqual(_linear_algebra_build(module), dict(blas=None, lapack=None))

    def test_optional(self):
        self.assertEqual(_linear_algebra_build(None), dict(blas=None, lapack=None))
        self.assertEqual(set(_environment()["linear_algebra_build"]), {"numpy","scipy"})
