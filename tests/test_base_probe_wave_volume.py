import unittest

import numpy as np
from scipy.linalg import eigh

from benchmarks.base_probe_arrival_plane import readout
from benchmarks.base_probe_arrival_volume import operator
from benchmarks.base_probe_wave_drag import DRAG, POINT, SIZE, TAU
from benchmarks.base_probe_wave_volume import augmented, responses, study


class DampedVolume(unittest.TestCase):
    def test_poles_match_augmented_dynamics(self):
        frequencies = np.array([0., DRAG/2, DRAG, DRAG+1, 2700., 37000.])
        for tau in TAU:
            direct = np.stack([augmented(w*w, tau) for w in frequencies], axis=-1)
            np.testing.assert_allclose(responses(frequencies, tau), direct,
                                       atol=1e-17, rtol=1e-9)

    def test_full_tensor_modal_comparison(self):
        apply, m, _ = operator(1, 2, 2, SIZE)
        mass = np.tile(m.ravel(), 3)
        shape = (3, *m.shape)
        k = np.column_stack([apply(x.reshape(shape)).ravel() for x in np.eye(len(mass))])
        square, modes = eigh(mass[:, None]*k, np.diag(mass))
        load = modes.T @ (mass[:, None]*np.repeat(np.eye(3), m.size, axis=0))
        tip = modes.reshape(*shape, -1)[:, -1]
        y, z = [readout(1, 2, .1*q/l) for q, l in zip(POINT[1:], SIZE[1:], strict=True)]
        response = np.einsum("j,k,ijkm->im", y, z, tip)
        pieces = []
        for i, tau in enumerate(TAU):
            direct = np.stack([augmented(w, tau) for w in square], axis=-1)
            pieces.append(np.einsum("dgm,m,md->gd", direct, response[i], load))
        result = study(2, 1, 2)
        np.testing.assert_allclose(result["by_axis_m"], np.stack(pieces, axis=1),
                                   atol=1e-17, rtol=1e-9)

    def test_axis_refinement_and_extra_nodes(self):
        original = study(12, 2, 1)
        other = study(12, 2, 1, extra=30)
        np.testing.assert_allclose(original["minus_green_m"], other["minus_green_m"], atol=1e-17)
        self.assertLess(max(study(6, 1, 2)["norms_m"]), 1e-8)
        self.assertGreater(max(original["norms_m"]), 1e-8)
