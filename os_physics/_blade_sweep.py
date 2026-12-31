"""Optical subcycling of rigid translations added to a deformed blade."""
import numpy as np

from ._retrace import project, blade_power, secondary_power, reflection, screens
from .surface_contact import _array


def sweep_group(blades, spec, surfaces):
    group = [np.asarray(surfaces[tuple(b["face"])]) for b in screens(blades)]
    return Sweep(group[0], others=group[1:], **spec)


def _cut(cuts, pair):
    x, y = pair
    if (x < 0 < y) or (y < 0 < x):
        cuts.add(float(x/(x-y)))


def _partition(cuts, origins, d, triangles, bounce=True):
    # A translated plane has a fixed normal. Its specular ray therefore
    # also has affine endpoint origins and a fixed direction.
    depths = []
    for index, (mesh, offsets) in enumerate(triangles):
        for triangle in mesh:
            a, b, c = triangle
            matrix = np.column_stack((b-a, c-a, -d))
            if abs(np.linalg.det(matrix)) <= 1e-12*np.linalg.norm(np.cross(b-a, c-a)):
                continue
            u, v, distance = np.linalg.solve(matrix, (origins-offsets-a).T)
            for pair in (u, v, 1-u-v, distance):
                _cut(cuts, pair)
            for previous in depths:
                _cut(cuts, previous-distance)
            depths.append(distance)
            if bounce and index and len(triangles) > 2:
                other = [item for j, item in enumerate(triangles) if j and index != j]
                _partition(cuts, origins+distance[:, None]*d, reflection(triangle, d), other, False)


class Sweep:
    def __init__(self, faces, *, times_s, translation_m, others=()):
        self.faces = np.asarray(faces)
        self.group = [self.faces, *others]
        self.ids = [np.unique(face) for face in self.group]
        ids = np.concatenate(self.ids)
        if np.unique(ids).size != ids.size:
            raise ValueError("independent blade translations require disjoint nodes")
        n = len(times_s)
        self.times = _array(times_s, (n,), "blade times_s")
        shape = (n, len(self.group), 3) if others else (n, 3)
        self.offset = _array(translation_m, shape, "translation_m").reshape(n, -1)
        if n < 2 or self.times[0] != 0 or np.any(np.diff(self.times) <= 0) or self.offset[0].any():
            raise ValueError("increase blade times_s from zero with zero initial translation_m")

    def at(self, t):
        return np.array([np.interp(t, self.times, col) for col in self.offset.T]).reshape(-1, 3)

    def integrate(self, t, dt, xyz, moved, temperature, stage, name, faces, d, calc,
                  upstream, laws, stacks, blade, surfaces):
        # Hold elastic displacement and temperature at their implicit values.
        # On the resulting rigid sweep, barycentric weights and ray distance
        # are affine. Partition at every projected triangle entry or exit.
        start = self.at(t-dt)
        delta = self.at(t)-start
        cuts = {0., 1.}
        if np.intersect1d(faces, np.concatenate(self.ids)).size:
            raise ValueError("keep translated blades separate from receiver nodes")
        triangles = [(moved[faces], np.zeros((2, 3)))]
        for face, initial, step in zip(self.group, start, delta):
            triangles.append((moved[face], np.array([initial, initial+step])))
        for point in calc["points_m"]:
            origin = point-upstream*d
            _partition(cuts, np.array([origin, origin]), d, triangles)
        grid = sorted(cuts)
        shifted = moved.copy()
        average = np.zeros(len(xyz))
        intercepted = absorbed = secondary = reflected = 0.
        segments = []
        for left, right in zip(grid, grid[1:]):
            offset = start + .5*(left+right)*delta
            for ids, translation in zip(self.ids, offset):
                shifted[ids] = moved[ids]+translation
            q, hits = project(xyz, shifted, temperature, stage, name, faces, d, calc,
                              upstream, laws, stacks, blade, surfaces)
            average += (right-left)*q
            width = dt*(right-left)
            absorbed += width*blade_power(hits)
            intercepted += width*sum(h["incident_W"] for h in hits if "blade" in h)
            secondary += width*secondary_power(hits)
            reflected += width*sum(h.get("secondary", h)["reflected_W"]
                                   for h in hits if "blade" in h)
            segments.append(dict(times_s=[t-dt+dt*left, t-dt+dt*right],
                                 translation_m=offset.squeeze().tolist(), hits=hits))
        return average, dict(segments=segments, blade_J=absorbed, intercepted_J=intercepted,
                             reflected_blade_J=reflected, nodal_W=average.tolist(),
                             **(dict(secondary_J=secondary) if isinstance(blade, list) else {}),
                             absorbed_J=float(average.sum()*dt))
