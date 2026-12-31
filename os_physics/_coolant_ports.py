"""Irreversible losses at two fittings and a submerged jet in a stirred tank."""

import numpy as np


class Ports:
    def __init__(self, tanks, streams):
        # Rows correspond to the two fittings in geometry order, then mixing.
        self.area = np.array([p["area_m2"] for p in tanks.pipes])
        self.ideal_share = np.zeros_like(self.area)
        self.forward = np.zeros((3, len(self.area)))
        self.backward = np.zeros_like(self.forward)
        for i, stream in enumerate(streams):
            if "ports" not in stream:
                continue
            pair = stream.pop("ports")
            if not isinstance(pair, (tuple, list)) or len(pair) != 2:
                raise ValueError("give two ports in pipe order")
            for k, port in enumerate(pair):
                keys = ("area_m2", "K_to_pipe", "K_to_tank")
                if not isinstance(port, dict) or set(port) != set(keys):
                    raise ValueError(f"give port data {keys}")
                a, enter, leave = (port[key] for key in keys)
                if any(type(x) not in (float, int) for x in (a, enter, leave)):
                    raise ValueError("give numeric port data")
                if not (0 < a < np.inf and 0 <= enter < np.inf and 0 <= leave < np.inf):
                    raise ValueError("give positive port area and nonnegative loss coefficients")
                scale = .5*tanks.rho/a/a
                incoming, outgoing = (self.forward, self.backward) if k == 0 else (
                    self.backward, self.forward)
                incoming[k, i] = scale*enter
                outgoing[k, i] = scale*leave
                outgoing[2, i] = scale  # full jet kinetic head at the receiving tank
            self.ideal_share[i] = pair[0]["area_m2"]/sum(p["area_m2"] for p in pair)
        if not np.isfinite([self.forward, self.backward]).all():
            raise ValueError("unresolved port resistance")

    def drops(self, q):
        return np.where(q >= 0, self.forward, self.backward)*q*abs(q)

    def report(self, heat, impulse):
        return dict(fitting_J=heat[:2].T.tolist(), mixing_J=heat[2].tolist(),
                    impulse_N_s=impulse.T.tolist(), total_J=heat.sum(axis=0).tolist())

    def constant(self, q, dt):
        drops = self.drops(q)
        return self.report(dt*q*drops, -dt*self.area*drops)

    def returns(self, displaced):
        """Equal incremental head across two parallel, quasi-steady paths."""
        discharge = displaced >= 0
        resistance = np.where(discharge, [self.backward[0]+self.backward[2],
                                           self.forward[1]+self.forward[2]],
                              [self.forward[0], self.backward[1]])
        # For R0*f0² = R1*f1² the first share is sqrt(R1)/(sqrt(R0)+sqrt(R1)).
        # Two ideal inlets get equal speeds.
        # With no fitting data retain the original second-port convention.
        roots = np.sqrt(resistance)
        left = np.divide(roots[1], roots.sum(axis=0), out=self.ideal_share.copy(),
                         where=roots.sum(axis=0) > 0)
        return np.column_stack((left*displaced, (1-left)*displaced))

    def return_heat(self, i, outward, dt):
        """Independent pressure-balanced stroke, with no interaction with mean flow."""
        r = np.where(outward >= 0, [self.backward[0,i], self.forward[1,i]],
                     [self.forward[0,i], self.backward[1,i]])
        jet = np.array([self.backward[2,i], self.forward[2,i]])
        return r*abs(outward)**3/dt**2, jet*np.maximum(outward, 0)**3/dt**2
