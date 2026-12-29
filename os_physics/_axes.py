"""Common active orientation correction for material row axes."""
import numpy as np
from scipy.spatial.transform import Rotation


def material_axes(spec, label):
    axes = np.asarray(spec["axes"], float)
    if (axes.shape != (3, 3) or not np.isfinite(axes).all()
            or not np.allclose(axes @ axes.T, np.eye(3), atol=1e-10, rtol=0)
            or np.linalg.det(axes) < 0):
        raise ValueError(f"{label} axes must be right-handed orthonormal rows")
    if "rotvec_rad" in spec:
        vector = np.asarray(spec["rotvec_rad"], float)
        if vector.shape != (3,) or not np.isfinite(vector).all():
            raise ValueError("rotvec_rad needs three finite components in the structure frame")
        axes = Rotation.from_rotvec(vector).apply(axes)
    return axes
