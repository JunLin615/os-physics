"""Massless Cartesian exterior faces with loads and optional cooling."""
import numpy as np


class SurfaceCooling:
    def __init__(self, name, bc, nodes, positions, area, resistance, times, sigma, frame, shape,
                 origin, spacing, *, allow_fixed=False):
        radiation = {"emissivity", "surroundings_K"}
        convection = {"h_W_m2K", "ambient_K"}
        cooling = set(bc)-{"absorption", "external_flux"}
        fixed = allow_fixed and set(bc) == {"temperature_K"}
        if not fixed and cooling not in (set(), convection, radiation, convection | radiation):
            raise ValueError("use emissivity with surroundings_K and/or h_W_m2K with ambient_K")
        eps = bc.get("emissivity", 0.)
        if "emissivity" in bc and (type(eps) not in (float, int) or not 0 < eps <= 1):
            raise ValueError("face emissivity must be in (0,1]")

        def schedule(key, default):
            values = np.asarray(bc.get(key, default), float)
            if (not np.isfinite(values).all() or
                    (values.ndim and (times is None or values.shape != (len(times)-1,)))):
                raise ValueError(f"face {key} requires a finite scalar or one value per interval")
            if np.any(values < 0) or (key != "h_W_m2K" and np.any(values == 0)):
                raise ValueError("positive face bath temperatures and nonnegative h_W_m2K required")
            return values

        self.fixed = schedule("temperature_K", None) if fixed else None
        self.name = name
        self.nodes = nodes
        self.r = resistance
        self.radiative = sigma*area*eps
        self.sky = schedule("surroundings_K", 300.)
        self.air = schedule("ambient_K", self.sky)
        self.film = area*schedule("h_W_m2K", 0.)
        self.report = dict(nodes=nodes.tolist(), centers_m=positions.tolist(),
                           cell_face_area_m2=float(area))
        self.maps = {}
        self.loads = {}
        self.inward = 0.
        for key, label in (("absorption", "absorbed"), ("external_flux", "external_flux")):
            if key in bc:
                from ._absorbed_map import absorbed_map
                self.maps[label], self.report[key] = absorbed_map(
                    bc[key], name, frame, shape, area, times, origin, spacing, positions,
                    signed=key == "external_flux")
        if times is not None:
            self.report["interval_end_K"] = []

    def apply(self, power, index):
        self.loads = {name: maps[0 if len(maps) == 1 else index] for name, maps in self.maps.items()}
        self.inward = sum(self.loads.values())
        power[self.nodes] += self.inward

    def evaluate(self, temperatures, index):
        def sample(values):
            return values[index] if values.ndim else float(values)

        sky, air, h = map(sample, (self.sky, self.air, self.film))
        cell = temperatures[self.nodes]
        if self.fixed is not None:
            self.temperature = np.full_like(cell, sample(self.fixed))
            self.prescribed = (cell-self.temperature)/self.r
            self.convection = self.radiation = np.zeros_like(cell)
            return self.prescribed, 1/self.r
        if not self.radiative:
            self.temperature = (cell+self.r*(self.inward+h*air))/(1+self.r*h)
            self.convection = h*(self.temperature-air)
            self.radiation = np.zeros_like(cell)
            return self.convection, h/(1+self.r*h)
        # F(T) = T - Tcell + R (Q(T) - Pin) is increasing and convex on T>0.
        # Newton from the largest participating temperature approaches
        # the unique root from above.
        face = np.maximum(cell+self.r*self.inward, max(sky, air if h else sky))
        for _ in range(60):
            film = h*(face-air)
            radiated = self.radiative*(face-sky)*(face+sky)*(face**2+sky**2)
            slope = h+4*self.radiative*face**3
            delta = ((face-cell)+self.r*(film+radiated-self.inward))/(1+self.r*slope)
            if np.all(abs(delta) <= 4*np.finfo(float).eps*face):
                self.temperature = face
                self.convection = film
                self.radiation = radiated
                return film+radiated, slope/(1+self.r*slope)
            face -= delta
        raise ValueError(f"surface balance did not converge on {self.name}")

    def result(self):
        if self.fixed is not None:
            self.report["fixed_face_W"] = self.prescribed.tolist()
        for name, values in self.loads.items():
            self.report[name+"_W"] = values.tolist()
        return dict(self.report, temperature_K=self.temperature.tolist(),
                    convection_W=self.convection.tolist(), radiation_W=self.radiation.tolist())
