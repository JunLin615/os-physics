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

    def bounds(self, lower, upper):
        lower.fill(self.t[0])
        upper.fill(self.t[-1])

    def pair(self, i, j, temperatures):
        return self(temperatures)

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


class GridMaterials(GridConductivity):
    """Independent bounded conductivity and optional heat storage per region."""

    def __init__(self, materials, n, volume, transient):
        if not isinstance(materials, dict) or not materials or any(
                not isinstance(name, str) or not name.strip() for name in materials):
            raise ValueError("grid materials require nonempty names")
        self.groups = {}
        self.owner = [None]*n
        self.storage = []
        self.report = dict(materials={})
        for name in sorted(materials):
            spec = materials[name]
            required = {"nodes", "k_W_mK"}
            if not isinstance(spec, dict) or set(spec) not in (
                    required, required | {"density_kg_m3", "cp_J_kgK"}):
                raise ValueError("give nodes and k_W_mK per material, optionally density_kg_m3 and cp_J_kgK")
            ids = spec["nodes"]
            if not isinstance(ids, list) or not ids or not isinstance(spec["k_W_mK"], dict):
                raise ValueError("materials require nonempty nodes and a k_W_mK table")
            law = GridConductivity(spec["k_W_mK"])
            for i in ids:
                if type(i) is not int or not 0 <= i < n or self.owner[i] is not None:
                    raise ValueError("each material node must be a unique grid index")
                self.owner[i] = law
            self.groups[name] = ids, law
            row = dict(nodes=ids, k_W_mK=law.report)
            if "cp_J_kgK" in spec:
                rho, cp = spec["density_kg_m3"], spec["cp_J_kgK"]
                if (type(rho) not in (int, float) or not np.isfinite(rho) or rho <= 0
                        or not isinstance(cp, dict) or set(cp) != {"source", "csv_text"}):
                    raise ValueError("give a positive density_kg_m3 and a cp_J_kgK table")
                if not transient:
                    raise ValueError("material heat capacity requires times_s")
                row.update(density_kg_m3=rho, storage_index=len(self.storage))
                self.storage.append(dict(cp, nodes=ids, mass_kg=float(volume*rho)))
            self.report["materials"][name] = row
        if None in self.owner:
            raise ValueError("grid materials must cover every node")

    def bounds(self, lower, upper):
        for ids, law in self.groups.values():
            lower[ids], upper[ids] = law.t[0], law.t[-1]

    def __call__(self, t):
        k = np.empty_like(t)
        for ids, law in self.groups.values():
            k[ids] = law(t[ids])
        return k

    def pair(self, i, j, temperatures):
        return np.stack([self.owner[i](temperatures[..., 0]),
                         self.owner[j](temperatures[..., 1])], axis=-1)
