"""Isobaric sensible enthalpy of a carrier and two suspended gas classes."""
from math import fsum

import numpy as np
from scipy.linalg import expm
from scipy.sparse.linalg import expm_multiply


def _positive(values, shape):
    a = np.array(values, float)
    if a.shape != shape or not np.all((a > 0) & np.isfinite(a)):
        raise ValueError("check positive temperature or specific heat and dimensions")
    return a


class Exchange:
    def __init__(self, pipe, volume, m, gas, *, liquid_K, liquid_cp_J_kgK,
                 relaxation_s_inv, class_K=None, liquid_fraction=None):
        self.rate = np.array(relaxation_s_inv, float)
        if self.rate.shape != (2,) or not np.all((self.rate >= 0) & np.isfinite(self.rate)):
            raise ValueError("give two nonnegative thermal relaxation rates")
        self.cp = gas["gas_R_J_kgK"]*gas["gamma"]/(gas["gamma"]-1)
        self.capacity = volume*pipe["density_kg_m3"]*_positive(liquid_cp_J_kgK, ())
        self.full = self.capacity
        fraction = np.ones(len(m)) if liquid_fraction is None else _positive(liquid_fraction, (len(m),))
        if np.any(fraction > 1):
            raise ValueError("liquid fraction exceeds unity")
        self.capacity *= fraction
        t = gas["gas_K"] if class_K is None else _positive(class_K, m.shape)
        self.energy = np.column_stack((self.cp*m*t, self.capacity*_positive(liquid_K, (len(m),))))
        self.limit = volume*gas["pressure_Pa"]/gas["gas_R_J_kgK"]
        self.check()

    def check(self):
        if not np.all(self.energy[:, :2].sum(axis=1)/self.cp < self.limit):
            raise ValueError("hot gas exhausts cell volume")

    def start(self, cmd, feed, turnover):
        self.before = self.energy.copy()
        inlet = _positive(cmd["inlet_K"], ())
        gas = _positive(cmd.get("inlet_class_K", [inlet, inlet]), (2,))
        self.feed = np.r_[self.cp*feed*gas, self.full*turnover*inlet]
        if feed.any() and feed@gas >= turnover*self.limit:
            raise ValueError("hot gas exhausts incoming stream")
        self.outlet = np.zeros(3)
        self.removed = np.zeros_like(self.energy[:, :2])
        self.exchanged = np.zeros_like(self.removed)

    def advect(self, operator, order, count):
        state = np.vstack((self.feed/count, self.energy[order], self.outlet))
        result = expm_multiply(operator, state)
        self.energy[order] = result[1:-1]
        self.outlet = result[-1]

    def relax(self, m, dt):
        # Evolve the two gas-minus-liquid temperature differences together.
        # Restore common temperature by conservation, even for a stiff rate.
        for i, (c, energy) in enumerate(zip(self.cp*m, self.energy)):
            if not c.any():
                continue
            cap = self.capacity[i]
            liquid = energy[2]/cap
            diff = np.divide(energy[:2], c, out=np.full(2, liquid), where=c>0)-liquid
            matrix = np.diag(self.rate) + c*self.rate/cap
            final = expm(-dt*matrix)@diff
            temp = (fsum(energy)-c@final)/(cap+sum(c))
            change = c*(temp+final)-energy[:2]
            self.exchanged[i] += change
            energy[:2] += change
            energy[2] -= sum(change)
        self.check()

    def merge(self, fraction):
        converted = self.energy[:, 0]*fraction
        self.energy[:, 0] -= converted
        self.energy[:, 1] += converted

    def remove(self, loss):
        separated = self.energy[:, :2]*loss
        self.energy[:, :2] -= separated
        self.removed += separated

    def report(self, m):
        liquid = self.energy[:, 2]/self.capacity
        temp = np.divide(self.energy[:, :2], self.cp*m,
                         out=np.repeat(liquid[:, None], 2, axis=1), where=m>0)
        mass = m.sum(axis=1)
        mean = np.divide((m*temp).sum(axis=1), mass, out=liquid.copy(), where=mass>0)
        change = self.energy-self.before
        error = fsum([*change.flat, *self.removed.flat, *self.outlet, *(-self.feed)])
        return mean.tolist(), dict(liquid_K=liquid.tolist(), class_K=temp.tolist(),
                                   heat_to_gas_J=self.exchanged.tolist(),
                                   separated_J=self.removed.tolist(), outlet_J=self.outlet.tolist(),
                                   inlet_J=self.feed.tolist(), change_J=change.tolist(),
                                   energy_error_J=error)
