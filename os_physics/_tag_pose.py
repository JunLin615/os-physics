"""Reference-area rigid fits and nodal residuals on imported P1 faces."""
import numpy as np

from .overlap import TRIANGLE_RULE
from .transfer import _rotation, _transform


class _Face:
    def __init__(self, xyz, surfaces, label):
        if not isinstance(label, (list, tuple)) or tuple(label) not in surfaces:
            raise ValueError("observe a named [body, group] face")
        global_faces = np.asarray(surfaces[tuple(label)])
        self.nodes = np.unique(global_faces)
        self.tri = np.searchsorted(self.nodes, global_faces)
        self.x = xyz[self.nodes]
        a, b, c = self.x[self.tri].transpose(1, 0, 2)
        area = np.linalg.norm(np.cross(b-a, c-a), axis=1)/2
        self.area = float(area.sum())
        self.w = np.repeat(area/(3*self.area), 3)
        self.center = self.w @ self.sample(self.x)
        self.local = self.x-self.center
        self.q = self.sample(self.local)

    def sample(self, field):
        return (TRIANGLE_RULE @ field[self.tri]).reshape(-1, 3)

    def fit(self, displacement):
        d = displacement[self.nodes]
        mean = self.w @ self.sample(d)
        # Degree two quadrature integrates the cross covariance and squared residual.
        y = self.local+(d-mean)
        r = _rotation(self.sample(y).T @ (self.w[:, None]*self.q))
        t = mean+(np.eye(3)-r) @ self.center
        residual = y @ r-self.local
        rms = float(np.sqrt(self.w @ np.sum(self.sample(residual)**2, axis=1)))
        return r, t, residual, rms


def observe(xyz, surfaces, result, observations):
    if not isinstance(observations, dict) or not observations:
        raise ValueError("provide named observations")
    output = {}
    for name, spec in observations.items():
        if (not isinstance(name, str) or not name.strip() or "/" in name
                or not isinstance(spec, dict) or set(spec) != {"face", "datum"}):
            raise ValueError("each named observation needs face and datum")
        face = _Face(xyz, surfaces, spec["face"])
        datum = _Face(xyz, surfaces, spec["datum"])
        history = []
        for i, step in enumerate(result["history"]):
            d = np.asarray(step["structure"]["displacement_m"])
            r, t, residual, rms = face.fit(d)
            rd, td, _, base_rms = datum.fit(d)
            row = dict(index=i, **_transform(r, t), displacement_m=d[face.nodes].tolist(),
                       residual_m=residual.tolist(), rms_m=rms,
                       datum=dict(**_transform(rd, td), rms_m=base_rms),
                       relative=_transform(rd.T @ r, rd.T @ (t-td)))
            if "temperature_K" in step:
                row["temperature_K"] = np.asarray(step["temperature_K"])[face.nodes].tolist()
                row["area_mean_K"] = float(face.w @ np.asarray(row["temperature_K"])[face.tri].ravel())
            if "time_s" in step:
                row["time_s"] = step["time_s"]
            history.append(row)
        output[name] = dict(frame=result["frame"], face=spec["face"], datum=spec["datum"],
                            nodes=face.nodes.tolist(), points_m=face.x.tolist(),
                            triangles=face.tri.tolist(), area_m2=face.area,
                            centroid_m=face.center.tolist(), history=history)
    return output
