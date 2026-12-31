"""Pressure-driven mean flow with leaky moving restrictions and hard stops."""

import numpy as np
from scipy.integrate import solve_ivp

from ._coolant_mean import _curve


class Carrier:
    def __init__(self, tanks, *, max_step_s, valves, release_N=1e-14):
        n = len(tanks.pipes)
        if tanks.mean is None or len(valves) != n or not 0 < max_step_s < np.inf:
            raise ValueError("continuous mean needs initial mean flow, one valve or null per pipe and positive step")
        if not 0 < release_N < np.inf:
            raise ValueError("give a positive numerical lift threshold")
        self.release = release_N
        self.limit = max_step_s
        self.valves = [i for i, v in enumerate(valves) if v is not None]
        self.x = np.zeros(n)
        self.u = np.zeros(n)
        self.mass = np.ones(n)
        self.travel = np.ones(n)
        self.overlap = np.zeros(n)
        self.area = np.zeros(n)
        self.leak = np.ones(n)
        self.factor = np.zeros(n)
        self.bounce = np.zeros(n)
        self.capture = np.zeros(n)
        for i in self.valves:
            v = valves[i]
            spec = dict(position_m=self.x, speed_m_s=self.u, mass_kg=self.mass,
                        travel_m=self.travel, overlap_m=self.overlap, piston_m2=self.area,
                        leak_m2=self.leak, port_m2=self.factor, restitution=self.bounce,
                        capture_m_s=self.capture)
            if set(v) != set(spec) or not all(np.isfinite(list(v.values()))):
                raise ValueError(f"give finite valve data {list(spec)}")
            for key, a in spec.items():
                a[i] = v[key]
            if not (0 <= self.x[i] <= self.travel[i] and 0 <= self.overlap[i] < self.travel[i]
                    and 0 <= self.bounce[i] <= 1 and min(self.mass[i], self.area[i], self.leak[i],
                                                         self.factor[i]) > 0 and self.capture[i] >= 0):
                raise ValueError("check spool travel, overlap, mass, restitution, capture and positive areas")
        self.ends = np.array([p["ends"] for p in tanks.pipes]).T
        self.pipe_area = np.array([p["area_m2"] for p in tanks.pipes])
        self.I = tanks.rho*np.array([p["length_m"] for p in tanks.pipes])/self.pipe_area

    def segments(self, tanks, streams, duration):
        """Yield sign-consistent increments for the existing tank and jacket operators."""
        n = len(tanks.mean)
        if len(streams) != n:
            raise ValueError("give one stream per pipe")
        streams = [dict(s) for s in streams]
        force = np.array([s.pop("actuator_N", 0.) for s in streams], float)
        linear = np.array([s.get("mean_drag_Pa_s_m3", 0.) for s in streams], float)
        quad = np.array([s.get("quadratic_Pa_s2_m6", 0.) for s in streams], float)
        if (not np.isfinite([force, linear, quad]).all() or min(linear.min(), quad.min()) < 0
                or force.shape != (n,) or np.any(force[self.area == 0])):
            raise ValueError("check mean resistances and apply finite actuator force only to valves")
        curves = [_curve(s, np.inf) for s in streams]
        start, end = self.ends
        # Rows: flow, position, velocity, transferred volume, pump work,
        # pump loss, line heat, throttle heat, liquid and piston impulses.
        # Optional fitting and jet powers, followed by their axial forces.
        state = np.zeros((16 if tanks.ports else 10, n))
        state[:3] = tanks.mean, self.x, self.u
        initial_speed = self.u.copy()
        cushion = tanks.capacity-tanks.volume
        p0 = tanks.pressure
        feedback = tanks.phases is not None and tanks.phases.displace
        held = {}
        hits = []
        clock = 0.

        def hydraulic(y):
            q, x, u = y[:3]
            opening = np.clip((x-self.overlap)/(self.travel-self.overlap), 0., 1.)
            relative = q-self.area*u
            jet = relative/(self.leak+self.factor*opening)
            drop = np.where(self.area > 0, .5*tanks.rho*jet*abs(jet), 0.)
            return drop, relative, force+self.area*drop

        def rhs(t, flat):
            y = flat.reshape(state.shape)
            q, x, u, v = y[:4]
            delta = np.bincount(end, v, len(p0))-np.bincount(start, v, len(p0))
            if np.any(delta >= cushion):
                raise ValueError("unresolved cushion volume, reduce continuous mean step")
            p = p0*(1-delta/cushion)**(-tanks.gamma)
            head, loss = np.zeros(n), np.zeros(n)
            for i, c in enumerate(curves):
                if c is not None:
                    if not c[0, 0] <= q[i] <= c[0, -1]:
                        raise ValueError("continuous flow outside pump curve, check range or reduce step")
                    head[i], loss[i] = np.interp(q[i], c[0], c[1]), np.interp(q[i], c[0], c[2])
            throttle, relative, drive = hydraulic(y)
            drag = (linear+quad*abs(q))*q
            net = p[start]-p[end]+head-drag-throttle
            if tanks.ports:
                drops = tanks.ports.drops(q)
                net -= drops.sum(axis=0)
            acc = drive/self.mass
            for i in held:
                acc[i] = 0.
            rates = [net/self.I, u, acc, q, q*head, loss, q*drag, relative*throttle,
                     self.pipe_area*net, drive]
            if tanks.ports:
                rates.extend(q*drops)
                rates.extend(-self.pipe_area*drops)
            return np.array(rates).ravel()

        def impact(i, side, offset=0.):
            before = state[2, i]
            after = -self.bounce[i]*before
            if abs(after) <= self.capture[i]:
                after = 0.
            state[1, i] = 0. if side == 1 else self.travel[i]
            state[2, i] = after
            hits.append(dict(pipe=i, offset_s=offset, position_m=state[1, i],
                             before_m_s=before, after_m_s=after,
                             support_N_s=self.mass[i]*(before-after),
                             heat_J=.5*self.mass[i]*(before**2-after**2)))

        def wall(i, side):
            def distance(t, y):
                return y[n+i] if side == 1 else self.travel[i]-y[n+i]
            distance.direction = -1
            distance.terminal = True
            return distance

        def lift(i, side):
            def inward(t, y):
                return side*hydraulic(y.reshape(state.shape))[2][i]-self.release
            inward.direction = 1
            inward.terminal = True
            return inward

        for i in self.valves:
            for side, bound in [(1, 0.), (-1, self.travel[i])]:
                if state[1, i] == bound:
                    if side*state[2, i] < 0:
                        impact(i, side)
                    if state[2, i] == 0 and side*hydraulic(state)[2][i] < self.release:
                        held[i] = side

        while clock < duration:
            if feedback and tanks.phases.pipe:
                self.I = tanks.phases.pipe.inertia
            events = [lambda t, y, i=i: y[i] for i in range(n)]
            stops = []
            for i in self.valves:
                if i in held:
                    events.append(lift(i, held[i]))
                    stops.append((i, 0))
                else:
                    for side in (1, -1):
                        events.append(wall(i, side))
                        stops.append((i, side))
            # A rebound starts exactly on a wall. If the first trial step
            # already comes back to it, an event search can instead find t0.
            # Resolve a part of the outgoing flight before searching again.
            acceleration = hydraulic(state)[2]/self.mass
            departing = [abs(state[2,i]/acceleration[i]) for i in self.valves
                         if state[1,i] in (0., self.travel[i]) and state[2,i]*acceleration[i] < 0]
            first = min(self.limit, duration-clock, .25*min(departing)) if departing else None
            sol = solve_ivp(rhs, (clock, duration), state.ravel(), events=events, dense_output=True,
                            method="DOP853", first_step=first, rtol=1e-10, atol=1e-16, max_step=self.limit)
            if not sol.success or sol.t[-1] <= clock:
                raise ValueError("unresolved spool clock, check capture speed and step")
            cuts = {sol.t[-1]}
            for i, roots in enumerate(sol.t_events[:n]):
                if np.any(sol.y[i]):
                    cuts.update(t for t in roots if clock < t < sol.t[-1])
            for right in sorted(cuts):
                dt = right-clock
                previous = state
                state = sol.sol(right).reshape(previous.shape).copy()
                clock = right
                support = np.zeros(n)
                increments = state-previous
                for i in held:
                    support[i] = increments[9, i]
                if right == sol.t[-1]:
                    for (i, side), times in zip(stops, sol.t_events[n:]):
                        # A terminal root can suppress a simultaneous stop
                        # on another pipe. Group within the root clock resolution.
                        bound = 0. if side == 1 else self.travel[i]
                        tol = 8*np.finfo(float).eps*(self.travel[i]+abs(state[2,i]))
                        coincident = (side*state[2,i] < 0 and
                                      abs(state[1,i]-bound) <= tol)
                        if len(times) or coincident:
                            if side:
                                impact(i, side, dt)
                                if not state[2, i] and side*hydraulic(state)[2][i] < self.release:
                                    held[i] = side
                            else:
                                del held[i]
                heat = np.zeros(n)
                for hit in hits:
                    heat[hit["pipe"]] += hit["heat_J"]
                    support[hit["pipe"]] += hit["support_N_s"]
                q, self.x, self.u = state[:3]
                if np.any(self.x < 0) or np.any(self.x > self.travel):
                    raise ValueError("missed spool boundary, reduce continuous mean step")
                initial = tanks.mean
                kinetic = .5*self.I*(q**2-initial**2)
                piston = .5*self.mass*(self.u**2-initial_speed**2)
                momentum = self.pipe_area*self.I*(q-initial)
                mean = increments[3]/dt
                audit = dict(initial_m3_s=initial.tolist(), final_m3_s=q.tolist(),
                             average_m3_s=mean.tolist(), pump_work_J=increments[4].tolist(),
                             drag_heat_J=(increments[6]+increments[7]+heat).tolist(),
                             throttle_heat_J=increments[7].tolist(), stop_heat_J=heat.tolist(),
                             kinetic_change_J=kinetic.tolist(), momentum_change_N_s=momentum.tolist(),
                             impulse_N_s=increments[8].tolist(),
                             impulse_error_N_s=(momentum-increments[8]).tolist(),
                             actuator_work_J=(force*increments[1]).tolist(),
                             spool_change_J=piston.tolist(), spool_support_N_s=support.tolist(),
                             spool_drive_N_s=increments[9].tolist(),
                             spool_error_N_s=(self.mass*(self.u-initial_speed)+support-increments[9]).tolist(),
                             hits=hits, position_m=self.x.tolist(), speed_m_s=self.u.tolist())
                # Pressure drives the entire integrated trajectory. Apply the
                # thermal pressure correction only once that trajectory ends.
                if tanks.walls and not feedback:
                    audit["wall_step_s"] = duration if right == duration else 0.
                if tanks.ports:
                    audit["ports"] = tanks.ports.report(increments[10:13], increments[13:])
                yield dt, (q, audit, [dict(flow_m3_s=v, pump_loss_W=w/dt)
                                      for v, w in zip(mean, increments[5])])
                initial_speed = self.u.copy()
                hits = []
                if feedback:
                    # Restart from the actual hydrothermal state at each
                    # reversal or stop. Only volume is relative to p0.
                    state[3] = 0.
                    cushion = tanks.capacity-tanks.volume
                    p0 = tanks.pressure
                    break
