"""Cellwise isotropic conductivity evaluated at current center temperatures."""
import numpy as np

from .material_table import _columns


class GridConductivity:
    def __init__(self, spec):
        if set(spec) != {"source", "csv_text"}:
            raise ValueError("grid conductivity needs source and csv_text")
        data = _columns(**spec)
        if set(data) != {"T_K", "k_W_mK"}:
            raise ValueError("grid conductivity requires T_K or T_C and k_W_mK")
        self.t, self.k = data["T_K"], data["k_W_mK"]
        if (not np.isfinite([self.t, self.k]).all() or min(self.t) <= 0 or
                min(self.k) <= 0 or np.any(np.diff(self.t) <= 0)):
            raise ValueError("need increasing positive kelvin and positive grid conductivity")
        self.report = dict(source=spec["source"], temperature_K=self.t.tolist(),
                           k_W_mK=self.k.tolist())

    def __call__(self, t):
        return np.interp(t, self.t, self.k)

    def prepare(self, geometry, links, surfaces):
        # At assembly unit k was used, so half-cell resistances are d/(2 A).
        self.m = len(links)
        self.contact = np.zeros(self.m)
        for row in geometry.get("contacts", []):
            self.contact[row["link_index"]] = row["resistance_K_W"]
        self.half = np.empty(self.m)
        for index, (i, j, conductance) in enumerate(links):
            self.half[index] = .5/conductance
        for row in geometry.get("contacts", []):
            self.half[row["link_index"]] = row["half_cell_K_W"][0]
        self.boundaries = [(face, face.r) for face in surfaces]

    def update(self, t, left, right, g):
        k = self(t)
        i, j = left[:self.m], right[:self.m]
        g[:self.m] = 1/(self.half*(1/k[i]+1/k[j])+self.contact)
        for face, half in self.boundaries:
            face.r = half/k[face.nodes]
