from unittest import TestCase

import numpy as np

from benchmarks.offset_mirror import free, offset
from os_physics import solve


class OffsetMirror(TestCase):
    def test_stress_free(self):
        for n in (1, 2):
            out = solve(free(n, 2))
            fields = out["fields"]
            x, y, z = np.asarray(out["case"]["structure"]["nodes_m"]).T
            np.testing.assert_allclose(fields["temperature_K"], 300+1000*x, atol=1e-10, rtol=0)
            exact = .01*np.column_stack(((x*x-y*y-z*z)/2, x*y, x*z))
            np.testing.assert_allclose(fields["structure"]["displacement_m"], exact, atol=1e-16)
            m = out["anchors"]["heater"]["mirror"]
            np.testing.assert_allclose(m["path_gradient"], [0, 1e-4, 1e-4], rtol=1e-9)
            self.assertAlmostEqual(m["residual_rms_m"], 1e-6/np.sqrt(90), places=15)

    def test_reversal(self):
        a, b = [solve(offset(2, sign*.001, sign*.1)) for sign in (-1, 1)]
        g, h = [o["anchors"]["heater"]["mirror"] for o in (a, b)]
        self.assertGreater(g["path_gradient"][1], 1e-6)
        np.testing.assert_allclose(g["path_gradient"], -np.asarray(h["path_gradient"]), atol=1e-14)
        self.assertAlmostEqual(g["residual_rms_m"], h["residual_rms_m"], places=15)
        self.assertEqual(a["anchors"]["pad+"]["foundation_index"], 1)
        self.assertAlmostEqual(a["fields"]["projection"]["mapped_W"], 1.)
        self.assertEqual(solve(a["case"])["structure"], a["fields"]["structure"])
        np.testing.assert_allclose(a["fields"]["structure"]["foundation_force_N"], 0, atol=1e-10)

    def test_invalid(self):
        for key in ("junction", "pad+"):
            case = offset(2)
            case["anchors"][key]["foundation"] = dict(faces=[], stiffness_N_m3=1)
            with self.assertRaisesRegex(ValueError, key.replace("+", "[+]")):
                solve(case)
        with self.assertRaisesRegex(ValueError, "even counts"):
            solve(offset(3))
