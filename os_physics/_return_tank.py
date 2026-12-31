"""Thermal storage and external volume exchange at a loop node or hydrostatic port."""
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


def _stratified(diag, forward, backward, rhs, density):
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
        if density is None:
            break
        stable = np.diff(density(temp)) <= 0.
        if stable.all():
            break
        separate[separate] = stable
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
        outlet = data.pop("vented_drain", None)
        self.orifice = None
        self.area = None
        if "area_m2" in data:
            self.area = _schedule(data.pop("area_m2"), None, "area_m2")[0]
        self.gravity = None
        self.rim = np.inf
        if "overflow_m" in data or "gravity_m_s2" in data:
            if self.area is None:
                raise ValueError("give area_m2 for overflow or hydrostatic feedback")
            if "overflow_m" in data:
                self.rim = _schedule(data.pop("overflow_m"), None, "overflow_m")[0]
            if "gravity_m_s2" in data:
                self.gravity = _schedule(data.pop("gravity_m_s2"), None, "gravity_m_s2")[0]
                if "density" not in data:
                    raise ValueError("give tank density for hydrostatic feedback")
        self.discharge = None
        if "overflow_m2_s" in data:
            if not np.isfinite(self.rim):
                raise ValueError("give overflow_m with overflow_m2_s")
            self.discharge = _schedule(data.pop("overflow_m2_s"), None, "overflow_m2_s")[0]
        self.elevation = None
        self.lift = 0.
        if "base_m" in data or "line_density_kg_m3" in data:
            self.elevation = data.pop("base_m", None)
            if (self.gravity is None or type(self.elevation) not in (float, int)
                    or not np.isfinite(self.elevation) or "line_density_kg_m3" not in data):
                raise ValueError("give finite base_m, line_density_kg_m3 and gravity_m_s2")
            rho = _schedule(data.pop("line_density_kg_m3"), None, "line_density_kg_m3")[0]
            self.lift = self.gravity*rho*self.elevation
        self.table = None
        if "density" in data:
            law = data.pop("density")
            if not isinstance(law, dict) or set(law) != {"temperature_K", "kg_m3"}:
                raise ValueError("give tank density temperature_K and kg_m3")
            temp, rho = (np.asarray(law[k], float) for k in ("temperature_K", "kg_m3"))
            if (temp.ndim != 1 or temp.size < 2 or rho.shape != temp.shape
                    or not np.isfinite([temp, rho]).all() or np.any(np.diff(temp) <= 0)
                    or temp[0] <= 0 or np.any(rho <= 0)):
                raise ValueError("give positive density on increasing positive temperature_K")
            self.table = temp, rho
        self.expose = data.pop("expose_layers", False)
        if type(self.expose) is not bool or (self.expose and (self.area is None or "layers" not in data)):
            raise ValueError("give boolean expose_layers for tank layers with area_m2")
        self.pickup = None
        if "pickup_m" in data:
            if self.area is None or self.gravity or "supply_layer" in data:
                raise ValueError("pickup_m needs area_m2 without gravity or supply_layer")
            self.pickup = self.area*cv*_schedule(data.pop("pickup_m"), None, "pickup_m", zero=True)[0]
            self.expose = True
        self.buoyancy = data.pop("buoyancy", False)
        if type(self.buoyancy) is not bool or (self.buoyancy and "layers" not in data):
            raise ValueError("give boolean buoyancy for bottom-to-top tank layers")
        self.detailed = "layers" in data or "makeup" in spec or self.area is not None or self.table is not None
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
        self.limit = np.inf if self.area is None else self.area*self.rim*cv
        if self.capacity[:-1].sum() >= self.limit:
            raise ValueError("place overflow_m above the base of the top layer")
        if self.discharge is None and self.capacity.sum() > self.limit:
            raise ValueError("initial level exceeds overflow_m")
        self.density(self.initial)
        self.state = np.tile(self.initial, (len(commands), 1))
        self.cv = cv
        self.flow = self.drain = self.source = np.zeros(len(commands))
        self.suction = 0.
        self.fill, self.bleed = self.feed, self.draw
        if "vented_drain" in spec:
            if (not isinstance(outlet,dict) or self.pickup is None or "makeup" in spec
                    or np.isfinite(self.rim) or set(outlet) != {
                        "effective_m2","height_m","gravity_m_s2","roof_m"}):
                raise ValueError("vented_drain needs pickup_m, effective_m2, height_m, "
                                 "gravity_m_s2 and roof_m without makeup or overflow")
            self.roof = _schedule(outlet["roof_m"],None,"roof_m")[0]
            self.suction = self.area*cv*_schedule(outlet["height_m"],None,"height_m",zero=True)[0]
            self.orifice = _schedule(outlet["effective_m2"],None,"effective_m2")[0]
            self.g = _schedule(outlet["gravity_m_s2"],None,"gravity_m_s2")[0]
            if (self.roof*self.area*cv < self.capacity.sum() or self.orifice >= self.area
                    or max(self.pickup,self.suction) > self.roof*self.area*cv):
                raise ValueError("check vented_drain roof and orifice dimensions")
        if "makeup" in spec:
            if isinstance(makeup, dict) and "bleed_m" in makeup:
                if self.pickup is None or "bleed_layer" in makeup:
                    raise ValueError("give bleed_m with pickup_m and without bleed_layer")
                makeup = makeup.copy()
                self.suction = self.area*cv*_schedule(makeup.pop("bleed_m"), None, "bleed_m", zero=True)[0]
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

        if self.pickup is not None:
            if makeup and "bleed_layer" in makeup:
                raise ValueError("give bleed_m instead of bleed_layer with pickup_m")
            edges = np.cumsum(self.capacity)[:-1]
            self.draw, self.bleed = np.searchsorted(edges, [self.pickup, self.suction], side="right")

    def events(self, clock):
        """Capacity path in J/K. Balanced circulation leaves only prescribed fill and suction."""
        if self.suction > self.limit:
            raise ValueError("place bleed_m at or below overflow_m")
        edges = np.unique(np.r_[np.cumsum(self.capacity)[:-1], self.pickup, self.suction, self.limit])
        edges = edges[np.isfinite(edges)]
        if self.orifice is not None:
            # sqrt(head) decreases linearly until the vented outlet dries.
            initial = self.capacity.sum()
            scale = self.area*self.cv
            root = np.sqrt(max(0.,initial-self.suction)/scale)
            speed = self.orifice/self.area*np.sqrt(self.g/2.)
            cuts = {0.:initial,clock[-1]:initial}
            if root:
                cuts[clock[-1]] = self.suction+scale*max(0.,root-speed*clock[-1])**2
                for edge in edges[(edges >= self.suction) & (edges < initial)]:
                    end_root = np.sqrt((edge-self.suction)/scale)
                    t = (initial-edge)/(scale*speed*(root+end_root))
                    if t <= clock[-1]:
                        cuts[t] = edge
            return sorted(cuts), [cuts[t] for t in sorted(cuts)]
        levels = [self.capacity.sum()]
        times = [0.]
        for end, fill, drain in zip(clock[1:], self.flow, self.drain):
            while times[-1] < end:
                start, level = times[-1], levels[-1]
                # At the opening, an intermittent draw can take at most the fill.
                actual = (drain if level > self.suction else
                          min(fill, drain) if level == self.suction else 0.)
                slope = (fill-actual)*self.cv
                # Above the rim the excess capacity obeys X' = net - k X.
                # The ideal rim instead clips positive net inflow immediately.
                k = 0.
                if level > self.limit or (level == self.limit and slope > 0):
                    if self.discharge is None:
                        slope = 0.
                    else:
                        k = self.discharge/self.area
                        slope -= k*(level-self.limit)
                stop = end
                duration = end-start
                final = level+slope*(-np.expm1(-k*duration)/k if k else duration)
                if slope:
                    candidates = edges[edges > level] if slope > 0 else edges[edges < level]
                    if candidates.size:
                        boundary = candidates[0 if slope > 0 else -1]
                        delta = (boundary-level)/slope
                        if k and k*delta >= 1.:
                            crossing = np.inf
                        else:
                            crossing = start+(-np.log1p(-k*delta)/k if k else delta)
                        if crossing <= end+8*np.spacing(end):
                            stop = end if abs(crossing-end) <= 8*np.spacing(end) else crossing
                            final = boundary
                if stop <= start:
                    raise ValueError("tank crossings too close for this time resolution")
                times.append(stop)
                levels.append(final)
        return times, levels

    def sample(self, times, path):
        level = np.interp(times, *path)
        if self.orifice is not None:
            t,y = map(np.asarray,path)
            if y[0] > self.suction:
                level = self.suction+np.interp(times,t,np.sqrt(y-self.suction))**2
                # Preserve exact layer and pickup capacities at event times.
                level[np.searchsorted(times,t)] = y
            self.drain = -np.diff(level)/self.cv/np.diff(times)
        if self.discharge is not None:
            # Stage, motion and other tank cuts can lie inside a spilling arc.
            t, y = map(np.asarray, path)
            i = np.searchsorted(t, times[1:])-1
            mask = (np.maximum(y[i], y[i+1]) > self.limit) & (times[1:] != t[i+1])
            j = i[mask]
            k = self.discharge/self.area
            f = np.expm1(-k*(np.asarray(times[1:])[mask]-t[j]))/np.expm1(-k*(t[j+1]-t[j]))
            level[1:][mask] = y[j]+f*(y[j+1]-y[j])
        self.end = level[1:]
        self.dry = np.maximum(level[:-1], self.end) <= self.pickup
        self.request = self.drain
        self.drain = np.where(np.maximum(level[:-1], self.end) > self.suction, self.request,
                              np.where(np.minimum(level[:-1], self.end) < self.suction, 0.,
                                       np.minimum(self.flow, self.request)))
        excess = np.diff(times)*(self.flow-self.drain)*self.cv-np.diff(level)
        spilling = np.maximum(level[:-1], self.end) > self.limit
        if self.discharge is None:
            spilling = np.minimum(level[:-1], self.end) == self.limit
        self.spills = np.where(spilling, np.maximum(0., excess), 0.)

    def density(self, t):
        if self.table is None:
            return -t  # only the ordering is needed for default buoyancy
        temp, rho = self.table
        if np.any((t < temp[0]) | (t > temp[-1])):
            raise ValueError("tank layer outside density temperature_K table")
        return np.interp(t, temp, rho)

    def excess_fraction(self, dt):
        """Fraction of excess above the outlet retained by backward Euler."""
        if self.discharge is None:
            return 0.
        return 1./(1.+dt*self.discharge/self.area)

    def column(self, j, dt, top_m3):
        """Unloaded pressure rise, hydraulic resistance and spill threshold."""
        weight = self.gravity*self.density(self.state[j])/self.area
        fixed = self.lift + weight[:-1] @ (self.capacity[:-1]/self.cv)
        free = top_m3 + dt*(self.flow[j]-self.drain[j])
        rim = (self.limit-self.capacity[:-1].sum())/self.cv
        return fixed + weight[-1]*free, dt*weight[-1], fixed + weight[-1]*rim

    def _moving_surface(self, previous, capacity, dt, rate, draw, enthalpy, j):
        # Fixed layer boundaries below the initial top layer. The highest
        # occupied cell holds the free surface, even across multi-cell jumps.
        fill, drain = self.flow[j]*self.cv, self.drain[j]*self.cv
        total = capacity.sum()+dt*((fill-drain)+(rate-draw))
        if self.pickup is not None:
            total = self.end[j]
            if not total and not capacity.any():
                # At a dry bottom drain, any makeup passes straight through.
                target = np.full_like(previous, self.source[j]) if fill else previous
                return target, np.zeros_like(self.axial), capacity, np.zeros_like(self.axial), 0.
            spill = self.spills[j]
        else:
            if total <= 0.:
                raise ValueError(f"tank exhausted at step {j}, reduce net withdrawal")
            spill = max(0., total-self.limit)*(1.-self.excess_fraction(dt))
            total -= spill
        bounds = np.minimum(np.cumsum(self.capacity), total)
        bounds[-1] = total
        new = np.diff(np.r_[0., bounds])
        # With event cuts a cell draining to exactly zero still transports
        # enthalpy until the cut. Keep its outgoing flux in the implicit solve.
        active = np.maximum(new, capacity) if self.pickup is not None else new
        last = np.flatnonzero(active > 0.)[-1]
        wet = slice(None, last+1)
        # Ports above the free surface follow it. Remap newly exposed
        # contents into that cell before the implicit solve. The swept
        # volume crossing old interfaces still enters the volume ledger.
        diag = new[wet]/dt+self.ua[wet]
        diag[min(last, self.draw)] += draw
        diag[min(last, self.bleed)] += drain
        diag[last] += spill/dt
        rhs = capacity[wet]/dt*previous[wet]+self.ua[wet]*self.bath[wet]
        rhs[last] += capacity[last+1:] @ previous[last+1:]/dt
        rhs[min(last, self.feed)] += enthalpy
        rhs[min(last, self.fill)] += fill*self.source[j]
        balance = (capacity-new)/dt
        for index, power in ((self.feed, rate), (self.draw, -draw),
                             (self.fill, fill), (self.bleed, -drain)):
            balance[min(index, last)] += power
        balance[last] -= spill/dt
        flux = np.cumsum(balance)[:-1]
        flux[last:] = -np.cumsum(capacity[:last:-1])[::-1]/dt
        forward = self.axial[:last]+np.maximum(flux[:last], 0.)
        backward = self.axial[:last]+np.maximum(-flux[:last], 0.)
        t, convection = _stratified(diag, forward, backward, rhs,
                                     self.density if self.buoyancy else None)
        # Extend the surface iterate for moving draws and pressure. This
        # cancels the extrapolated dry column in column() at convergence.
        dry = len(new)-len(t)
        return np.pad(t, (0, dry), mode="edge"), flux, new, np.pad(convection, (0, dry)), spill

    def _step(self, previous, capacity, dt, rate, draw, enthalpy, j):
        if self.expose:
            return self._moving_surface(previous, capacity, dt, rate, draw, enthalpy, j)
        # Only the top volume varies. Below it, signed flux through each
        # interface equals all inputs minus withdrawals in the cells below.
        fill = self.flow[j]*self.cv
        drain = self.drain[j]*self.cv
        new = capacity.copy()
        new[-1] += dt*((fill-drain)+(rate-draw))
        spill = max(0., new.sum()-self.limit)*(1.-self.excess_fraction(dt))
        new[-1] -= spill
        if new[-1] <= 0:
            raise ValueError(f"tank top layer exhausted at step {j}, reduce net withdrawal")
        edge = np.arange(len(self.axial))
        flux = (rate*(edge >= self.feed) - draw*(edge >= self.draw)
                + fill*(edge >= self.fill) - drain*(edge >= self.bleed))
        forward = self.axial + np.maximum(flux, 0.)
        backward = self.axial + np.maximum(-flux, 0.)
        diag = new/dt + self.ua
        diag[self.draw] += draw
        diag[-1] += spill/dt
        diag[self.bleed] += drain
        rhs = capacity/dt*previous + self.ua*self.bath
        rhs[self.feed] += enthalpy
        rhs[self.fill] += fill*self.source[j]
        target, convection = _stratified(diag, forward, backward, rhs, self.density if self.buoyancy else None)
        return target, flux, new, convection, spill

    def history(self, name, network, rows, steps):
        records = []
        old = previous = self.initial
        capacity = self.capacity
        targets = []
        for j, (row, dt) in enumerate(zip(rows, steps)):
            returning = {}
            outgoing = []
            for i, (branch, stream) in enumerate(zip(network, row["coolant_streams"])):
                downstream = branch["a" if stream.get("reverse") else "b"]
                if branch["b" if stream.get("reverse") else "a"] == name:
                    outgoing.append(stream["capacity_rate_W_K"])
                if downstream == name and stream["capacity_rate_W_K"]:
                    returning[i] = (stream["capacity_rate_W_K"], stream["outlet_K"])
            rate = fsum(w for w, _ in returning.values())
            enthalpy = fsum(w*t for w, t in returning.values())
            draw = rate if self.gravity is None else fsum(outgoing)
            target, flux, new, convection, spill = self._step(
                previous, capacity, dt, rate, draw, enthalpy, j)
            targets.append(target)
            # Use the accepted iterate, including any fixed-point mismatch.
            t = self.state[j]
            storage = capacity*(t-old) + (new-capacity)*t
            active = np.maximum(new, capacity) if self.pickup is not None else new
            cooling = dt*self.ua*(t-self.bath)*(active > 0.)
            gain = dt*fsum(w*(temp-t[self.draw]) for w, temp in returning.values())
            gain += dt*(rate-draw)*t[self.draw]
            spill_heat = spill*t[-1]
            volume = dt*self.flow[j]
            bled = dt*self.drain[j]
            extra = self.cv*(volume*(self.source[j]-t[self.bleed]) + (volume-bled)*t[self.bleed])
            record = dict(supply_K=float(t[self.draw]), target_K=float(target[self.draw]),
                          return_branches=list(returning), return_K=enthalpy/rate if rate else None,
                          capacity_rate_W_K=rate, storage_J=float(storage.sum()),
                          bath_out_J=float(cooling.sum()), return_gain_J=float(gain),
                          imbalance_J=float(gain+extra-spill_heat-cooling.sum()-storage.sum()))
            if self.detailed:
                record.update(layer_K=t.tolist(), layer_storage_J=storage.tolist(),
                              layer_bath_out_J=cooling.tolist(), interface_m3_s=(flux/self.cv).tolist(),
                              makeup_m3=float(volume), bleed_K=float(t[self.bleed]) if bled else None,
                              makeup_gain_J=float(extra))
            if self.area is not None:
                volumes = new/self.cv
                record.update(layer_m3=volumes.tolist(), level_m=float(volumes.sum()/self.area),
                              bleed_m3=float(bled))
            if np.isfinite(self.rim):
                record.update(overflow_m3=float(spill/self.cv), overflow_out_J=float(spill_heat))
            if self.table is not None:
                rho = self.density(t)
                record["density_kg_m3"] = rho.tolist()
                if self.gravity is not None:
                    record.update(hydrostatic_Pa=float(self.gravity*(rho @ volumes)/self.area),
                                  supply_rate_W_K=float(draw))
            if self.expose:
                record["surface_layer"] = int(np.flatnonzero(new > 0.)[-1]) if new.any() else None
                if self.pickup is not None:
                    record.update(pickup_dry=bool(self.dry[j]),
                                  air_m3=float(dt*(self.request[j]-self.drain[j])))
                    if self.orifice is not None:
                        head = max(0.,self.end[j]-self.suction)/(self.area*self.cv)
                        record.update(vent_in_m3=float(bled),
                                      headspace_m3=float(self.roof*self.area-self.end[j]/self.cv),
                                      outlet_end_m3_s=float(self.orifice*np.sqrt(2*self.g*head)))
                    if self.dry[j]:
                        record.update(supply_K=None, target_K=None)
                for key in ("layer_K", "density_kg_m3"):
                    if key in record:
                        record[key] = [x if v else None for x, v in zip(record[key], new)]
            if self.elevation is not None:
                record.update(elevation_head_Pa=float(self.lift),
                              surface_m=float(self.elevation+record["level_m"]))
            if self.buoyancy:
                record["buoyancy_J"] = (dt*convection).tolist()
            capacity = new
            records.append(record)
            old, previous = t, target
        return records, np.array(targets)
