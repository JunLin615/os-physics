"""Mass-specific sensible heat for groups of isothermal solid nodes."""
import numpy as np

from .material_table import _columns


class SolidStorage:
    def __init__(self, spec, node):
        if not isinstance(spec, dict) or set(spec) != {"nodes", "mass_kg", "source", "csv_text"}:
            raise ValueError("solid storage needs nodes, mass_kg, source and csv_text")
        ids = spec["nodes"]
        if not isinstance(ids, list) or not ids:
            raise ValueError("solid storage requires a nonempty list of nodes")
        self.ids = [node(i) for i in ids]
        if len(set(ids)) != len(ids):
            raise ValueError("duplicate solid storage node")
        mass = np.asarray(spec["mass_kg"], float)
        if mass.ndim == 0:
            mass = np.full(len(ids), mass)
        if mass.shape != (len(ids),) or not np.isfinite(mass).all() or min(mass) <= 0:
            raise ValueError("positive finite mass_kg per solid node required")
        self.mass = mass
        data = _columns(spec["source"], spec["csv_text"])
        if set(data) != {"T_K", "cp_J_kgK"}:
            raise ValueError("solid storage requires T_K or T_C and cp_J_kgK")
        self.t, self.cp = data["T_K"], data["cp_J_kgK"]
        if (not np.isfinite([self.t, self.cp]).all() or min(self.t) <= 0
                or min(self.cp) <= 0 or np.any(np.diff(self.t) <= 0)):
            raise ValueError("need increasing positive kelvin and positive solid specific heats")
        self.summary = dict(nodes=ids, mass_kg=mass.tolist(), source=spec["source"],
                            temperature_K=self.t.tolist(), cp_J_kgK=self.cp.tolist())

    def evaluate(self, current, previous):
        """Signed ΔH in J and its derivative at the current temperature in J/K."""
        end, start = current[self.ids], previous[self.ids]
        # Integrate crossed segments directly, avoiding subtraction of large
        # reference enthalpies for a small increment at high temperature.
        energy = np.zeros_like(self.mass)
        for i in range(len(self.t)-1):
            a, b = self.t[i:i+2]
            x, y = np.clip(start, a, b), np.clip(end, a, b)
            midpoint = ((x-a)+(y-a))/(2*(b-a))
            energy += (y-x)*((1-midpoint)*self.cp[i]+midpoint*self.cp[i+1])
        return self.mass*energy, self.mass*np.interp(end, self.t, self.cp)
