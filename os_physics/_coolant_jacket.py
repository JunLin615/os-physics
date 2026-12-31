"""Exchange drag heat and temperature at coarse boundaries of acoustic runs."""
from math import ceil, fsum

import numpy as np

from . import thermal


class Jacket:
    def __init__(self, groups, resistance, *, max_step_s, nodes, log_drag_per_K,
                 reference_K, initial_K, capacity_J_K, power_W, links=(), convection=()):
        self.limit = max_step_s
        self.temp = initial_K
        self.base = resistance.copy()
        self.power = np.asarray(power_W, float)
        self.mean_power = np.zeros_like(self.power)
        self.network = dict(capacity_J_K=capacity_J_K, links=links, convection=convection)
        self.ref = np.asarray(reference_K, float)
        self.slope = np.asarray(log_drag_per_K, float)
        n = len(self.temp)
        if (not 0 < self.limit < np.inf or not n
                or any(a.shape != (n,) or not np.isfinite(a).all()
                       for a in (self.power, self.ref, self.slope))
                or not all(0 < x < np.inf for x in self.temp)
                or np.min(self.ref) <= 0 or len(nodes) != len(groups)):
            raise ValueError("check jacket step, node data and pipe mapping")
        for ids, (_, s) in zip(nodes, groups):
            if len(ids) != len(self.base[s]) or any(type(i)!=int or not 0<=i<n for i in ids):
                raise ValueError("give one jacket node per reach in pipe order")
        self.ids = np.concatenate(nodes)

    def clock(self, duration):
        blocks = ceil(duration/self.limit)
        return blocks, duration/blocks

    def intervals(self, duration):
        blocks, self.duration = self.clock(duration)
        for _ in range(blocks):
            self.loss = np.zeros_like(self.base)
            self.work = self.change = 0.
            with np.errstate(over="ignore"):
                factor = np.exp(self.slope*(np.asarray(self.temp)-self.ref))
                self.drag = self.base * factor[self.ids]
            if (not np.isfinite(self.drag).all()
                    or np.any((self.base > 0) & (self.drag == 0))):
                raise ValueError("unresolved thermal resistance correction")
            yield self.duration, self.drag

    def collect(self, loss, work, change, final):
        self.loss += loss
        self.work += work
        self.change += change
        if not final:
            return None
        deposited = np.bincount(self.ids, weights=self.loss, minlength=len(self.temp))
        result = thermal.solve(times_s=[0., self.duration], initial_K=self.temp,
                               power_W=self.power+self.mean_power+deposited/self.duration,
                               integrator="sparse_exponential", **self.network)
        initial = self.temp
        self.temp = result["temperature_K"]
        ledger = result["intervals"][0]
        external = fsum(self.power+self.mean_power)*self.duration
        balance = (self.work + external - self.change - ledger["stored_J"]
                   - ledger["environment_J"] - ledger["sink_J"])
        return dict(duration_s=self.duration, initial_K=initial, temperature_K=self.temp,
                    reach_drag_Pa_s_m3=self.drag.tolist(), deposited_J=deposited.tolist(),
                    external_J=external, port_work_J=float(self.work),
                    wave_change_J=float(self.change), thermal=ledger,
                    system_error_J=float(balance))
