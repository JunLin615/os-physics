"""Optical subcycling of rigid translations added to a deformed blade."""
import numpy as np

from ._retrace import project, blade_power
from .surface_contact import _array


class Sweep:
    def __init__(self, faces, *, times_s, translation_m):
        self.faces = np.asarray(faces)
        self.ids = np.unique(self.faces)
        n = len(times_s)
        self.times = _array(times_s, (n,), "blade times_s")
        self.offset = _array(translation_m, (n, 3), "translation_m")
        if n < 2 or self.times[0] != 0 or np.any(np.diff(self.times) <= 0) or self.offset[0].any():
            raise ValueError("increase blade times_s from zero with zero initial translation_m")

    def at(self, t):
        return np.array([np.interp(t, self.times, col) for col in self.offset.T])

    def integrate(self, t, dt, xyz, moved, temperature, stage, name, faces, d, calc,
                  upstream, laws, stacks, blade, surfaces):
        # Hold elastic displacement and temperature at their implicit values.
        # On the resulting rigid sweep, barycentric weights and ray distance
        # are affine. Partition at every projected triangle entry or exit.
        start = self.at(t-dt)
        delta = self.at(t)-start
        cuts = {0., 1.}
        for a, b, c in moved[self.faces]+start:
            A = np.column_stack((b-a, c-a, -d))
            if abs(np.linalg.det(A)) <= 1e-12*np.linalg.norm(np.cross(b-a, c-a)):
                continue
            for point in calc["points_m"]:
                rhs = point-upstream*d-a
                u, v, distance = np.linalg.solve(A, np.column_stack((rhs, rhs-delta)))
                for x, y in (u, v, 1-u-v, distance):
                    if (x < 0 < y) or (y < 0 < x):
                        cuts.add(float(x/(x-y)))
        grid = sorted(cuts)
        shifted = moved.copy()
        average = np.zeros(len(xyz))
        intercepted = reflected = absorbed = 0.
        segments = []
        for left, right in zip(grid, grid[1:]):
            offset = start + .5*(left+right)*delta
            shifted[self.ids] = moved[self.ids]+offset
            q, hits = project(xyz, shifted, temperature, stage, name, faces, d, calc,
                              upstream, laws, stacks, blade, surfaces)
            average += (right-left)*q
            width = dt*(right-left)
            absorbed += width*blade_power(hits)
            intercepted += width*sum(h["incident_W"] for h in hits if "blade" in h)
            reflected += width*sum(h["reflected_W"] for h in hits if "blade" in h)
            segments.append(dict(times_s=[t-dt+dt*left, t-dt+dt*right],
                                 translation_m=offset.tolist(), hits=hits))
        return average, dict(segments=segments, blade_J=absorbed, intercepted_J=intercepted,
                             reflected_blade_J=reflected, nodal_W=average.tolist(),
                             absorbed_J=float(average.sum()*dt))
