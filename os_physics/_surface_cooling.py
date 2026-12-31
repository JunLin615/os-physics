"""Massless Cartesian exterior faces with simultaneous convection and radiation."""
import numpy as np


class SurfaceCooling:
    def __init__(self, name, bc, nodes, positions, area, resistance, times, sigma, frame, shape,
                 origin, spacing):
        required = {"emissivity", "surroundings_K"}
        if set(bc)-{"absorption"} not in (required, required | {"h_W_m2K", "ambient_K"}):
            raise ValueError("radiating face needs emissivity and surroundings_K, "
                             "optionally h_W_m2K and ambient_K together")
        eps = bc["emissivity"]
        if type(eps) not in (float, int) or not 0 < eps <= 1:
            raise ValueError("face emissivity must be in (0,1]")

        def schedule(key, default):
            values = np.asarray(bc.get(key, default), float)
            if (not np.isfinite(values).all() or
                    (values.ndim and (times is None or values.shape != (len(times)-1,)))):
                raise ValueError(f"face {key} requires a finite scalar or one value per interval")
            if np.any(values < 0) or (key != "h_W_m2K" and np.any(values == 0)):
                raise ValueError("positive face bath temperatures and nonnegative h_W_m2K required")
            return values

        self.name = name
        self.nodes = nodes
        self.r = resistance
        self.radiative = sigma*area*eps
        self.sky = schedule("surroundings_K", None)
        self.air = schedule("ambient_K", self.sky)
        self.film = area*schedule("h_W_m2K", 0.)
        self.report = dict(nodes=nodes.tolist(), centers_m=positions.tolist(),
                           cell_face_area_m2=float(area))
        self.maps = None
        self.absorbed = 0.
        if "absorption" in bc:
            from ._absorbed_map import absorbed_map
            self.maps, self.report["absorption"] = absorbed_map(
                bc["absorption"], name, frame, shape, area, times, origin, spacing)
        if times is not None:
            self.report["interval_end_K"] = []

    def apply(self, power, index):
        self.absorbed = self.maps[0 if len(self.maps) == 1 else index]
        power[self.nodes] += self.absorbed

    def evaluate(self, temperatures, index):
        def sample(values):
            return values[index] if values.ndim else float(values)

        sky, air, h = map(sample, (self.sky, self.air, self.film))
        cell = temperatures[self.nodes]
        # F(T) = T - Tcell + R (Q(T) - Pabs) is increasing and convex on T>0.
        # Newton from the largest participating temperature approaches
        # the unique root from above.
        face = np.maximum(cell+self.r*self.absorbed, max(sky, air if h else sky))
        for _ in range(60):
            film = h*(face-air)
            radiated = self.radiative*(face-sky)*(face+sky)*(face**2+sky**2)
            slope = h+4*self.radiative*face**3
            delta = ((face-cell)+self.r*(film+radiated-self.absorbed))/(1+self.r*slope)
            if np.all(abs(delta) <= 4*np.finfo(float).eps*face):
                self.temperature = face
                self.convection = film
                self.radiation = radiated
                return film+radiated, slope/(1+self.r*slope)
            face -= delta
        raise ValueError(f"surface balance did not converge on {self.name}")

    def result(self):
        if self.maps is not None:
            self.report["absorbed_W"] = self.absorbed.tolist()
        return dict(self.report, temperature_K=self.temperature.tolist(),
                    convection_W=self.convection.tolist(), radiation_W=self.radiation.tolist())
