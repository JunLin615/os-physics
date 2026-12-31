"""Fixed-volume thermal storage at a pressure-balanced loop node."""
from math import fsum

import numpy as np
from scipy.linalg import solve_banded

from ._wall_coolant import _schedule


def _cell(cell):
    if not isinstance(cell, dict) or set(cell) not in (
            {"capacity_J_K", "initial_K"},
            {"capacity_J_K", "initial_K", "bath_K", "conductance_W_K"}):
        raise ValueError("give tank capacity_J_K, initial_K and optional bath_K with conductance_W_K")
    def scalar(key):
        return _schedule(cell[key], None, key)[0]
    initial = scalar("initial_K")
    return (scalar("capacity_J_K"), initial,
            scalar("conductance_W_K") if "bath_K" in cell else 0.,
            scalar("bath_K") if "bath_K" in cell else initial)


class Tank:
    def __init__(self, spec, cv, commands, count):
        if not isinstance(spec, dict):
            raise ValueError("give tank parameters by name")
        data = spec.copy()
        makeup = data.pop("makeup", None)
        self.detailed = "layers" in data or "makeup" in spec
        if "layers" in data:
            cells = data.pop("layers")
            if not isinstance(cells, list) or len(cells) < 2:
                raise ValueError("give at least two tank layers")
            self.axial = np.array(_schedule(data.pop("axial_W_K", 0.), len(cells)-1,
                                            "axial_W_K", zero=True))
            self.feed = data.pop("return_layer", 0)
            self.draw = data.pop("supply_layer", len(cells)-1)
            if data:
                raise ValueError("put capacities, initial temperatures and baths in layers")
        else:
            cells = [data]
            self.axial = np.empty(0)
            self.feed = self.draw = 0
        self.capacity, self.initial, self.ua, self.bath = np.array(
            [_cell(cell) for cell in cells], float).T
        self.state = np.tile(self.initial, (len(commands), 1))
        self.cv = cv
        self.flow = self.source = np.zeros(len(commands))
        self.fill, self.bleed = self.feed, self.draw
        if "makeup" in spec:
            if (not isinstance(makeup, dict) or set(makeup)-{"inlet_layer", "bleed_layer"}
                    != {"flow_m3_s", "temperature_K"}):
                raise ValueError("give makeup flow_m3_s and temperature_K")
            self.flow = np.array(_schedule(makeup["flow_m3_s"], count, "flow_m3_s",
                                           zero=True))[commands]
            self.source = np.array(_schedule(makeup["temperature_K"], count, "temperature_K"))[commands]
            self.fill = makeup.get("inlet_layer", self.feed)
            self.bleed = makeup.get("bleed_layer", self.draw)
        if any(type(i) is not int or not 0 <= i < len(cells)
               for i in (self.feed, self.draw, self.fill, self.bleed)):
            raise ValueError("give zero-based tank layer indices")

    def _step(self, previous, dt, rate, enthalpy, j):
        # Each inlet displaces its own volume to the paired outlet. Superpose
        # signed flows before upwinding so counterflows can cancel.
        fill = self.flow[j]*self.cv
        edge = np.arange(len(self.axial))
        def route(a, b):
            return (edge >= a).astype(int) - (edge >= b)
        flux = rate*route(self.feed, self.draw) + fill*route(self.fill, self.bleed)
        forward = self.axial + np.maximum(flux, 0.)
        backward = self.axial + np.maximum(-flux, 0.)
        diag = self.capacity/dt + self.ua
        diag[self.draw] += rate
        diag[self.bleed] += fill
        diag[:-1] += forward
        diag[1:] += backward
        rhs = self.capacity/dt*previous + self.ua*self.bath
        rhs[self.feed] += enthalpy
        rhs[self.fill] += fill*self.source[j]
        if len(diag) == 1:
            return rhs/diag, flux
        bands = np.vstack((np.r_[0., -backward], diag, np.r_[-forward, 0.]))
        return solve_banded((1, 1), bands, rhs), flux

    def history(self, name, network, rows, steps):
        records = []
        old = previous = self.initial
        targets = []
        for j, (row, dt) in enumerate(zip(rows, steps)):
            returning = {}
            for i, (branch, stream) in enumerate(zip(network, row["coolant_streams"])):
                downstream = branch["a" if stream.get("reverse") else "b"]
                if downstream == name and stream["capacity_rate_W_K"]:
                    returning[i] = (stream["capacity_rate_W_K"], stream["outlet_K"])
            rate = fsum(w for w, _ in returning.values())
            enthalpy = fsum(w*t for w, t in returning.values())
            target, flux = self._step(previous, dt, rate, enthalpy, j)
            targets.append(target)
            # Use the accepted iterate, including any fixed-point mismatch.
            t = self.state[j]
            storage = self.capacity*(t-old)
            cooling = dt*self.ua*(t-self.bath)
            gain = dt*fsum(w*(temp-t[self.draw]) for w, temp in returning.values())
            volume = dt*self.flow[j]
            extra = self.cv*volume*(self.source[j]-t[self.bleed])
            record = dict(supply_K=float(t[self.draw]), target_K=float(target[self.draw]),
                          return_branches=list(returning), return_K=enthalpy/rate if rate else None,
                          capacity_rate_W_K=rate, storage_J=float(storage.sum()),
                          bath_out_J=float(cooling.sum()), return_gain_J=float(gain),
                          imbalance_J=float(gain+extra-cooling.sum()-storage.sum()))
            if self.detailed:
                record.update(layer_K=t.tolist(), layer_storage_J=storage.tolist(),
                              layer_bath_out_J=cooling.tolist(), interface_m3_s=(flux/self.cv).tolist(),
                              makeup_m3=float(volume), bleed_K=float(t[self.bleed]) if volume else None,
                              makeup_gain_J=float(extra))
            records.append(record)
            old, previous = t, target
        return records, np.array(targets)
