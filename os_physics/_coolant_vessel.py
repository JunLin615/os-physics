"""Finite vessel wall with a sealed ideal gas and stirred liquid."""
from math import fsum

import numpy as np
from scipy.linalg import expm


class Wall:
    def __init__(self, tank, gamma):
        spec = tank["wall"]
        keys = ("capacity_J_K", "initial_K", "cushion_K", "ambient_K",
                "liquid_W_K", "cushion_W_K", "ambient_W_K")
        if not isinstance(spec, dict) or set(spec) != set(keys):
            raise ValueError(f"give tank wall fields {keys}")
        data = np.array([spec[k] for k in keys], float)
        if (data.shape != (7,) or not np.isfinite(data).all()
                or min(data[:4]) <= 0 or min(data[4:]) < 0):
            raise ValueError("use positive tank wall capacity and temperatures, nonnegative conductances")
        self.capacity, self.temp, gas, self.ambient = data[:4]
        self.links = data[4:]
        # Fixed gas mass, constant Cv. Initial temperature fixes the charge.
        self.cv = tank["gas_Pa"]*(tank["capacity_m3"]-tank["liquid_m3"])/((gamma-1)*gas)
        self.gamma = gamma

    def advance(self, dt, liquid, heat, pressure, volume):
        gas = pressure*volume/((self.gamma-1)*self.cv)
        # Integrate cumulative heat from the wall into each neighbour.
        # Q_i' = G_i (Tw0 - Ti0 - sum(Q)/Cw - Q_i/Ci), 1/Cambient=0.
        system = np.zeros((4, 4))
        system[:3, :3] = -self.links[:, None]*(
            1/self.capacity + np.diag([1/heat, 1/self.cv, 0.]))
        system[:3, 3] = self.links*(self.temp-np.array([liquid, gas, self.ambient]))
        q = expm(dt*system)[:3, 3]
        before = self.temp
        self.temp -= fsum(q)/self.capacity
        final = gas + q[1]/self.cv
        new_p = pressure*(final/gas)
        new_t = liquid + q[0]/heat
        values = [self.temp, final, new_p, new_t]
        if not np.isfinite(values).all() or min(values) <= 0:
            raise ValueError("unresolved vessel heat exchange, check capacities and step")
        stored = self.capacity*(self.temp-before)
        error = stored+heat*(new_t-liquid)+self.cv*(final-gas)+q[2]
        return new_t, new_p, dict(duration_s=dt, wall_K=self.temp, cushion_K=final,
                                  adiabatic_Pa=pressure, to_liquid_J=q[0], to_cushion_J=q[1],
                                  to_ambient_J=q[2], stored_J=stored, error_J=error)
