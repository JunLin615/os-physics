"""Directional derivative of a moving stack on its accepted time history."""
from copy import deepcopy

import numpy as np
from scipy.integrate import solve_ivp

from .stage_stack import _numbers, _spec


class Variation:
    """Integrate one direction, including delayed requests and event-time shifts."""

    def __init__(self, spec, state, n, thermal_node, commands, saved, tracks, zones, windings):
        self.queue = None if commands is None else np.zeros_like(commands)
        self.held = None if commands is None else np.zeros(commands.shape[1])
        self.steps = 0
        self.crossings = []
        source = saved if saved is not None else spec
        self.harmonics = deepcopy(source.get("harmonics", [])) if isinstance(source, dict) else []
        self.drives = []
        if not isinstance(self.harmonics, list):
            raise ValueError("variation harmonics requires a list")
        for term in self.harmonics:
            _spec(term, {"frequency_Hz", "cos_N_Nm", "sin_N_Nm"}, set(), "variation harmonic")
            f = float(_numbers(term["frequency_Hz"], (), "frequency_Hz"))
            c, s = (_numbers(term[k], (n,6), k).ravel() for k in ("cos_N_Nm","sin_N_Nm"))
            if f < 0 or not (c.any() or (f and s.any())):
                raise ValueError("use nonnegative frequency and a nonzero harmonic")
            self.drives.append((f, c, s))
        if saved is not None:
            _spec(spec, set(), set(), "resumed variation")
            _spec(saved, {"state", "difference_scale"} |
                  ({"commands_N", "held_N"} if commands is not None else set()), {"harmonics"}, "variation restart")
            self.delta = _numbers(saved["state"], state.shape, "variation state")
            if commands is not None:
                self.queue = _numbers(saved["commands_N"], commands.shape, "variation commands_N")
                self.held = _numbers(saved["held_N"], self.held.shape, "variation held_N")
            scale = saved["difference_scale"]
        else:
            _spec(spec, set(), {"pose_m_rad", "velocity_m_rad_s", "temperature_K", "difference_scale", "harmonics",
                              "brake_tracks", "zone_K", "winding_K"},
                  "variation")
            scale = spec.get("difference_scale", .001)
            self.delta = np.zeros_like(state)
            for i, key in enumerate(("pose_m_rad", "velocity_m_rad_s")):
                if key in spec:
                    self.delta[i*6*n:(i+1)*6*n] = _numbers(spec[key], (n, 6), key).ravel()
            if "temperature_K" in spec:
                if thermal_node is None:
                    raise ValueError("variation temperature_K requires an explicit stage thermal node")
                index, capacity = thermal_node
                self.delta[index] = capacity*float(_numbers(spec["temperature_K"], (), "temperature_K"))
            for group, nodes in (("zone_K",zones), ("winding_K",windings)):
                values = spec.get(group,{})
                _spec(values,set(),set(nodes),group)
                for name, value in values.items():
                    index, capacity = nodes[name]
                    self.delta[index] = capacity*float(_numbers(value, (), group))
            fields = spec.get("brake_tracks",{})
            _spec(fields,set(),set(tracks),"variation brake_tracks")
            for name, direction in fields.items():
                track = tracks[name]
                allowed = {"temperature_K", "centre_m"}
                if track.plastic:
                    allowed.add("plastic_m")
                _spec(direction,set(),allowed,"track variation")
                local = self.delta[track.section]
                if "temperature_K" in direction:
                    field = _numbers(direction["temperature_K"],track.shape,"track temperature_K")
                    local[3:track.energy_end] = track.capacity*field.ravel()
                if "centre_m" in direction:
                    local[:2] = _numbers(direction["centre_m"],(2,),"track centre_m")
                if "plastic_m" in direction:
                    anchor = _numbers(direction["plastic_m"],(*track.shape[:2],2),"track plastic_m")
                    local[track.anchor] = anchor.ravel()
            if not self.delta.any() and not self.drives:
                raise ValueError("variation needs a nonzero initial direction")
        self.scale = float(_numbers(scale, (), "difference_scale"))
        if self.scale <= 0:
            raise ValueError("variation needs positive difference_scale")

    def load(self, time):
        if self.drives:
            return self.scale*sum(c*np.cos(2*np.pi*f*time) + s*np.sin(2*np.pi*f*time)
                                  for f,c,s in self.drives)

    def restart(self):
        result = dict(state=self.delta.tolist(), difference_scale=self.scale)
        if self.drives:
            result["harmonics"] = deepcopy(self.harmonics)
        if self.queue is not None:
            result.update(commands_N=self.queue.tolist(), held_N=self.held.tolist())
        return result

    def latch(self, servos, size, rise, lag):
        self.queue[:-1] = self.queue[1:]
        q, v = self.delta[:size], self.delta[size:2*size]
        for i, (_, jac, kp, kd, _, _, bias) in enumerate(servos.values()):
            offset = bias*rise(self.delta) if bias else 0.
            self.queue[-1, i] = -kp*(jac @ q + offset) - kd*(jac @ v)
        if not lag:
            self.held[:] = self.queue[0]

    def advance(self, trajectory, gaps, rates, step, terminal_gap=None):
        """Split the tangent ODE at transverse roots of signed gaps."""
        left, end = trajectory.t[[0,-1]]
        hits = sorted((t, i) for i, ts in enumerate(trajectory.t_events[:len(gaps)])
                      for t in ts if t > left and not (i == terminal_gap and abs(t-end) < 1e-14))
        h = self.scale
        plus = None if self.held is None else self.held*h
        minus = None if self.held is None else -plus

        def derivative(t, d):
            y = trajectory.sol(t)
            load = self.load(t)
            opposite = None if load is None else -load
            return (rates(t, y+h*d, plus, branch, y, load) -
                    rates(t, y-h*d, minus, branch, y, opposite))/(2*h)

        for f, _, _ in self.drives:
            if f:
                step = min(step, .125/f)
        for right, index in [*hits, (end, None)]:
            if left == right:
                raise ValueError("variation unresolved at simultaneous contacts or a cut")
            mid = (left+right)/2
            y = trajectory.sol(mid)
            branch = np.array([gap(mid, y) < 0 for gap in gaps], dtype=bool)
            out = solve_ivp(derivative, (left, right), self.delta, method="DOP853",
                            max_step=step, rtol=1e-8, atol=1e-15)
            if not out.success:
                raise ValueError(f"variation failed at {out.t[-1]} s: {out.message}")
            self.delta = out.y[:, -1]
            self.steps += len(out.t)-1
            if index is None:
                return branch
            y = trajectory.sol(right)
            normal, speed, key = gaps[index].gradient(right, y)
            if not speed or (speed > 0) != branch[index]:
                raise ValueError("variation unresolved at grazing or missed contact")
            shift = -float(normal @ self.delta[:len(normal)])/speed
            # At a moving root the pre-event field acts for an extra dt
            # and the post-event field for dt less, including all heat meters.
            before = rates(right, y, None, branch)
            branch[index] = not branch[index]
            after = rates(right, y, None, branch)
            self.delta += (before-after)*shift
            self.crossings.append(dict(time_s=float(right), shift_s=float(shift), **key))
            left = right

    def brake_shift(self, trajectory, guard):
        """Differentiate an isolated guard on the incoming constrained orbit."""
        time = trajectory.t[-1]
        # Use the same incoming mode and command on both sides of the
        # directional difference. In time, sample only the incoming orbit.
        start = max(trajectory.t[0], self.crossings[-1]["time_s"] if self.crossings else -np.inf)
        dt = min((time-start)/4, (trajectory.t[-1]-trajectory.t[-2])*.002)
        if dt <= 32*np.spacing(abs(time)):
            raise ValueError("variation unresolved at simultaneous brake switch")
        y = trajectory.sol(time)
        value = guard(time, y)
        def slope(h):
            a = guard(time-h, trajectory.sol(time-h))
            b = guard(time-2*h, trajectory.sol(time-2*h))
            return (3*value - 4*a + b)/(2*h)
        speed = slope(dt)
        if speed >= 0 or abs(speed-slope(2*dt)) > .01*abs(speed):
            raise ValueError("variation unresolved at grazing brake switch")
        h = self.scale
        held = None if self.held is None else self.held*h
        load = self.load(time)
        plus = guard(time, y+h*self.delta, held, load)
        minus = guard(time, y-h*self.delta, None if held is None else -held,
                      None if load is None else -load)
        return float((minus-plus)/(2*h*speed))
