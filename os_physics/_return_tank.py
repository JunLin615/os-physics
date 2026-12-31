"""Thermal storage and external volume exchange at a pressure-balanced loop node."""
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


def _stratified(diag, forward, backward, rhs, buoyancy):
    """Pool inverted neighbours, conserving energy across each mixed block."""
    # diag excludes outgoing inter-cell fluxes. On pooling, both internal
    # transfers cancel, leaving the same tridiagonal problem on fewer cells.
    separate = np.ones(len(forward), dtype=bool)
    while True:
        starts = np.r_[0, np.flatnonzero(separate)+1]
        d = np.add.reduceat(diag, starts)
        b = np.add.reduceat(rhs, starts)
        up, down = forward[separate], backward[separate]
        d[:-1] += up
        d[1:] += down
        if len(d) == 1:
            temp = b/d
        else:
            bands = np.vstack((np.r_[0., -down], d, np.r_[-up, 0.]))
            temp = solve_banded((1, 1), bands, b)
        if not buoyancy or np.all(temp[:-1] <= temp[1:]):
            break
        separate[separate] = temp[:-1] <= temp[1:]
    t = np.repeat(temp, np.diff(np.r_[starts, len(diag)]))
    # The residual of a prefix is its additional upward convective power.
    convection = np.cumsum(rhs-diag*t)[:-1] - (forward*t[:-1]-backward*t[1:])
    convection[separate] = 0.
    return t, convection


class Tank:
    def __init__(self, spec, cv, commands, count):
        if not isinstance(spec, dict):
            raise ValueError("give tank parameters by name")
        data = spec.copy()
        makeup = data.pop("makeup", None)
        self.area = None
        if "area_m2" in data:
            self.area = _schedule(data.pop("area_m2"), None, "area_m2")[0]
        self.buoyancy = data.pop("buoyancy", False)
        if type(self.buoyancy) is not bool or (self.buoyancy and "layers" not in data):
            raise ValueError("give boolean buoyancy for bottom-to-top tank layers")
        self.detailed = "layers" in data or "makeup" in spec or self.area is not None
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
        self.flow = self.drain = self.source = np.zeros(len(commands))
        self.fill, self.bleed = self.feed, self.draw
        if "makeup" in spec:
            if (not isinstance(makeup, dict) or set(makeup)-{"inlet_layer", "bleed_layer", "bleed_m3_s"}
                    != {"flow_m3_s", "temperature_K"}):
                raise ValueError("give makeup flow_m3_s and temperature_K")
            self.flow = np.array(_schedule(makeup["flow_m3_s"], count, "flow_m3_s",
                                           zero=True))[commands]
            self.drain = self.flow
            if "bleed_m3_s" in makeup:
                if self.area is None:
                    raise ValueError("give area_m2 for independent bleed_m3_s")
                self.drain = np.array(_schedule(makeup["bleed_m3_s"], count, "bleed_m3_s",
                                                zero=True))[commands]
            self.source = np.array(_schedule(makeup["temperature_K"], count, "temperature_K"))[commands]
            self.fill = makeup.get("inlet_layer", self.feed)
            self.bleed = makeup.get("bleed_layer", self.draw)
        if any(type(i) is not int or not 0 <= i < len(cells)
               for i in (self.feed, self.draw, self.fill, self.bleed)):
            raise ValueError("give zero-based tank layer indices")

    def _step(self, previous, capacity, dt, rate, enthalpy, j):
        # Only the top volume varies. Below it, signed flux through each
        # interface equals all inputs minus withdrawals in the cells below.
        fill = self.flow[j]*self.cv
        drain = self.drain[j]*self.cv
        new = capacity.copy()
        new[-1] += dt*(fill-drain)
        if new[-1] <= 0:
            raise ValueError(f"tank top layer exhausted at step {j}, reduce net withdrawal")
        edge = np.arange(len(self.axial))
        flux = (rate*(edge >= self.feed) - rate*(edge >= self.draw)
                + fill*(edge >= self.fill) - drain*(edge >= self.bleed))
        forward = self.axial + np.maximum(flux, 0.)
        backward = self.axial + np.maximum(-flux, 0.)
        diag = new/dt + self.ua
        diag[self.draw] += rate
        diag[self.bleed] += drain
        rhs = capacity/dt*previous + self.ua*self.bath
        rhs[self.feed] += enthalpy
        rhs[self.fill] += fill*self.source[j]
        target, convection = _stratified(diag, forward, backward, rhs, self.buoyancy)
        return target, flux, new, convection

    def history(self, name, network, rows, steps):
        records = []
        old = previous = self.initial
        capacity = self.capacity
        targets = []
        for j, (row, dt) in enumerate(zip(rows, steps)):
            returning = {}
            for i, (branch, stream) in enumerate(zip(network, row["coolant_streams"])):
                downstream = branch["a" if stream.get("reverse") else "b"]
                if downstream == name and stream["capacity_rate_W_K"]:
                    returning[i] = (stream["capacity_rate_W_K"], stream["outlet_K"])
            rate = fsum(w for w, _ in returning.values())
            enthalpy = fsum(w*t for w, t in returning.values())
            target, flux, new, convection = self._step(previous, capacity, dt, rate, enthalpy, j)
            targets.append(target)
            # Use the accepted iterate, including any fixed-point mismatch.
            t = self.state[j]
            storage = capacity*(t-old) + (new-capacity)*t
            cooling = dt*self.ua*(t-self.bath)
            gain = dt*fsum(w*(temp-t[self.draw]) for w, temp in returning.values())
            volume = dt*self.flow[j]
            bled = dt*self.drain[j]
            extra = self.cv*(volume*(self.source[j]-t[self.bleed]) + (volume-bled)*t[self.bleed])
            record = dict(supply_K=float(t[self.draw]), target_K=float(target[self.draw]),
                          return_branches=list(returning), return_K=enthalpy/rate if rate else None,
                          capacity_rate_W_K=rate, storage_J=float(storage.sum()),
                          bath_out_J=float(cooling.sum()), return_gain_J=float(gain),
                          imbalance_J=float(gain+extra-cooling.sum()-storage.sum()))
            if self.detailed:
                record.update(layer_K=t.tolist(), layer_storage_J=storage.tolist(),
                              layer_bath_out_J=cooling.tolist(), interface_m3_s=(flux/self.cv).tolist(),
                              makeup_m3=float(volume), bleed_K=float(t[self.bleed]) if bled else None,
                              makeup_gain_J=float(extra))
            if self.area is not None:
                volumes = new/self.cv
                record.update(layer_m3=volumes.tolist(), level_m=float(volumes.sum()/self.area),
                              bleed_m3=float(bled))
            if self.buoyancy:
                record["buoyancy_J"] = (dt*convection).tolist()
            capacity = new
            records.append(record)
            old, previous = t, target
        return records, np.array(targets)
