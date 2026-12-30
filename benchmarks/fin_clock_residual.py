"""Propagate independent spatial and time residuals through the clock fit."""
import json
from pathlib import Path

import numpy as np

from benchmarks.fin_clock_domain import Filter, search
from benchmarks.fin_drift import network
from benchmarks.fin_galerkin import ports
from benchmarks.fin_joint_clock import target
from os_physics import solve


class Taylor:
    """Dense filter solution on one affine ramp, including its primitive."""

    def __init__(self, s, a, b, gain, tau, state, degree):
        n = int(np.ceil(2*(b-a)/min(tau)))
        self.a = a
        self.step = dt = (b-a)/n
        dg, du = (gain[1]-gain[0])/n, (tau[1]-tau[0])/n
        y = self.coef = np.zeros((degree+1, n), complex)
        # Normalised coordinate x on [0,1] in each substep.
        t = np.arange(n)
        u = tau[0]+du*t
        g = gain[0]+dg*t
        e = np.exp(s*(a+dt*t))
        # Superpose forced response from zero and unit homogeneous solution.
        hom = np.zeros_like(y)
        hom[0] = 1.
        last = 0.
        for j in range(degree):
            f = dt/(u*(j+1))
            y[j+1] = f*(g*e+dg*last)-(dt+j*du)/(u*(j+1))*y[j]
            hom[j+1] = -(dt+j*du)/(u*(j+1))*hom[j]
            last, e = e, e*(s*dt)/(j+1)
        value = state[0]
        starts = np.empty(n, complex)
        for i, (z, p) in enumerate(zip(y.sum(axis=0), hom.sum(axis=0))):
            starts[i] = value
            value = z+p*value
        y += hom*starts
        # Terms below degree vanish. Bound the forcing tail starting at
        # degree by Taylor's integral remainder on the imaginary axis.
        residual = abs((1+degree*du/dt)*y[-1]-dg*last)+max(gain)*abs(e)
        self.error = float(max(residual))
        self.area = np.vstack([np.zeros(n), dt*y/np.arange(1, degree+2)[:, None]])
        totals = state[1]+np.cumsum(self.area.sum(axis=0))
        self.area[0] = np.r_[state[1], totals[:-1]]
        self.final = [value, totals[-1]]

    def __call__(self, times):
        t = (times-self.a)/self.step
        i = np.clip(t.astype(int), 0, self.coef.shape[1]-1)
        return np.array([np.polynomial.polynomial.polyval(t-i, c[:, i], tensor=False)
                         for c in (self.coef, self.area)])


def integrate(s, edges, gain, tau, state, degree=16):
    if type(degree) is not int or degree < 1 or min(tau) <= 0 or min(gain) < 0:
        raise ValueError("use positive order and time constants, nonnegative gain")
    pieces = []
    g, u = np.pad(gain, 1, mode="edge"), np.pad(tau, 1, mode="edge")
    for i, (a, b) in enumerate(zip(edges, edges[1:])):
        piece = Taylor(s, a, b, g[i:i+2], u[i:i+2], state, degree)
        pieces.append(piece)
        state = piece.final
    return pieces, max(piece.error for piece in pieces)


def compare():
    model = json.loads((Path(__file__).parents[1]/"examples/fin_channels.json").read_text())
    rod = model["loaded_cover"]["rod"]
    runs = model["runs"]
    frequencies = [run["frequency_Hz"] for run in runs]
    response = solve(dict(rod, kind="fin_impedance", frequency_Hz=frequencies))
    ref = (np.array(response["real_K_W"])+1j*np.array(response["imag_K_W"]))[:, 2:, 0]
    controls = []
    filters = []
    for i, run in enumerate(runs):
        series = []
        f = frequencies[i]
        for degree in (4, 8, 12):
            z, radius = ports(rod, f, degree)
            series.append(dict(degree=degree, difference_K_W=abs(z-ref[i]).tolist(),
                               radius_K_W=radius.tolist()))
        meshes = [dict(cells=[n, m], difference_K_W=abs(network(rod, f, n, m)-z).tolist())
                  for n, m in ((1200, 200), (4800, 800))]
        pair = []
        channels = []
        for j in (1, 0):
            ch = Filter(run, i, j, z[j], integrator=integrate, port_error=radius[j])
            pair.append(ch)
            ode = Filter(run, i, j, z[j])
            diff = []
            for point in ([.10, 0., -.5], [.12, 20., 0.], [.14, 40., .5]):
                diff.extend(abs(ch.evaluate(point, np.zeros(3))[0]
                                -ode.evaluate(point, np.zeros(3))[0]))
            channels.append(dict(port=j, combined_uK=ch.radius,
                                 time_uK=abs(ch.scale)*max(p.error for p in ch.pieces),
                                 max_ode_difference_uK=max(diff)))
        filters.append(pair)
        controls.append(dict(frequency_Hz=f, space=series, meshes=meshes, channels=channels))
    checks = []
    for clocks in (((.12, 20), (.12, 20)), ((.11, 0), (.13, 40))):
        data = [target(run, i, ref[i], *clock)
                for i, (run, clock) in enumerate(zip(runs, clocks, strict=True))]
        checks.append(dict(clocks=clocks, **search(filters, data, 1., 512)))
    return dict(controls=controls, checks=checks)


if __name__ == "__main__":
    print(json.dumps(compare(), allow_nan=False))
