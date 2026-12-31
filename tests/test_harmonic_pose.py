import unittest

import numpy as np

from os_physics import examples
from os_physics._tag_pose import harmonic, observe


class HarmonicPose(unittest.TestCase):
    def test_common_spin_and_local_distortion(self):
        square = np.array([[0.,0,0], [1,0,0], [1,1,0], [0,1,0]])
        x = np.vstack((square, square+[0,0,1]))
        triangles = np.array([[0,1,2],[0,2,3]])
        surfaces = {("a","top"): triangles, ("b","base"): triangles+4}
        spec = dict(top=dict(face=["a","top"], datum=["b","base"]))
        # A nonzero pre-rotation and unequal distortion at the reference state.
        r = np.array([[0.,-1,0],[1,0,0],[0,0,1]])
        y = x @ r.T + [.1, .2, .3]
        y[0] += [.02, .03, .04]
        y[6] += [.03, .04, -.02]
        spin = [.2, -.3, .1]
        translation = [.04, .02, -.1]
        u = np.cross(spin, y)+translation
        v = np.sin(3*y)
        row = dict(relative_real_m=u, relative_imag_m=v)
        harmonic(x, surfaces, y-x, spec, [row])
        out = row["observations"]["top"]
        for pose in [out, out["datum"]]:
            np.testing.assert_allclose(pose["rotation_real_rad"], spin, atol=1e-14)
        for vector in (out["relative"]["translation_real_m"], out["relative"]["rotation_real_rad"],
                       out["residual_real_m"]):
            np.testing.assert_allclose(vector, 0., atol=1e-14)
        # Differentiate the finite rigid fit with a nonrigid imaginary increment.
        h = 1e-6
        result = dict(frame="test", history=[
            dict(structure=dict(displacement_m=y-x+a*v)) for a in [-h, 0, h]])
        left, middle, right = observe(x, surfaces, result, spec)["top"]["history"]
        residual = np.subtract(right["residual_m"], left["residual_m"])/(2*h)
        np.testing.assert_allclose(out["residual_imag_m"], residual, atol=1e-9)
        for key in ("datum", "relative"):
            dt = np.subtract(right[key]["translation_m"], left[key]["translation_m"])/(2*h)
            dr = np.subtract(right[key]["rotation"], left[key]["rotation"])/(2*h)
            skew = dr @ np.array(middle[key]["rotation"]).T
            np.testing.assert_allclose(out[key]["translation_imag_m"], dt, atol=1e-9)
            np.testing.assert_allclose(out[key]["rotation_imag_rad"], skew[[2,0,1],[1,2,0]], atol=1e-9)

    def test_reassemble_face(self):
        report = examples.solve("analysis/mount_harmonic")
        face = report["observations"]["optic"]
        stage = face["history"][report["vibration"]["stage"]]
        r = np.asarray(stage["rotation"])
        y = (np.array(face["points_m"])+stage["residual_m"]) @ r.T
        for row in report["vibration"]["harmonic"]["responses"]:
            pose = row["observations"]["optic"]
            for part in ("real", "imag"):
                spin = pose[f"rotation_{part}_rad"]
                t = pose[f"translation_{part}_m"]
                residual = np.asarray(pose[f"residual_{part}_m"])
                u = np.asarray(row[f"relative_{part}_m"])[face["nodes"]]
                np.testing.assert_allclose(np.cross(spin, y)+t+residual @ r.T, u, atol=1e-20)
