"""Continuous timing boxes for the two synthetic fin runs (floating point)."""
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import linprog

from benchmarks.fin_drift import network
from benchmarks.fin_joint_clock import channel, target
from benchmarks.fin_switch import fit
from os_physics import solve


class Filter:
    """Unit harmonic response in the coordinate of the unshifted ramps."""

    def __init__(self, run, index, span, port, *, integrator=None, port_error=0.):
        windows, knots, settings = channel(run, index, span, 0., 0., 0.)
        self.windows = np.array(windows).T
        self.span = span
        self.scale = 500*port  # 0.5 mW in microkelvin
        self.s = 2j*np.pi*run["frequency_Hz"]
        gain, tau = np.array(settings).T
        self.knots = knots
        self.tau_max = max(tau)
        # d = s*y-y' solves tau*d' + (1+tau')d = tau'*s*y-gain'*exp(st).
        rates = abs(np.diff(tau)/np.diff(knots))
        self.d = max((rates*abs(self.s)*max(gain)
                      + abs(np.diff(gain)/np.diff(knots)))/(1-rates))
        self.speed = abs(self.s)*max(gain)+self.d

        def rhs(t, state):
            drive = np.interp(t, knots, gain)*np.exp(self.s*t)
            return [(drive-state[0])/np.interp(t, knots, tau), state[0]]

        start = min(windows[0][0]-2, knots[0])
        state = [gain[0]*np.exp(self.s*start)/(1+self.s*tau[0]), 0j]
        self.edges = [start, *knots, max(windows[-1][1]+2, knots[-1]+1)]
        if not np.isfinite(port_error) or port_error < 0:
            raise ValueError("use a nonnegative port error")
        self.filter_error = 0.
        self.scale_bound = abs(self.scale)+500*port_error
        self.radius = 500*port_error*max(gain)
        if integrator is not None:
            self.pieces, residual = integrator(self.s, self.edges, gain, tau, state)
            if not np.isfinite(residual) or residual < 0:
                raise ValueError("use a nonnegative filter residual")
            self.filter_error = abs(self.scale)*residual
            self.radius += self.filter_error
            return
        self.pieces = []
        for a, b in zip(self.edges, self.edges[1:]):
            sol = solve_ivp(rhs, (a, b), state, method="DOP853", dense_output=True,
                            rtol=2e-13, atol=1e-14)
            if not sol.success:
                raise ArithmeticError(sol.message)
            state = sol.y[:, -1]
            self.pieces.append(sol.sol)

    def evaluate(self, centre, half, *, nominal=False):
        """Complex means, derivatives, and bounds on variation and Taylor error."""
        delay, ppm, h = centre
        dd, dp, dh = half
        a, b = self.windows
        if self.span:
            x, y = a-h, b-h
            clock = np.zeros_like(a)
        else:
            x, y = self.windows*(1+ppm*1e-6)-delay-h
            clock = dd+b*dp*1e-6
        edges = np.r_[x, y]
        fields = np.empty((2, len(edges)), complex)
        ids = np.searchsorted(self.edges[1:-1], edges)
        for k, piece in enumerate(self.pieces):
            if np.any(ids == k):
                fields[:, ids == k] = piece(edges[ids == k])
        (left, area_a), (right, area_b) = np.split(fields, 2, axis=1)
        z = (area_b-area_a)/(y-x)
        slope = (right-left)/(y-x)
        rate = (b*(right-z)-a*(left-z))*1e-6/(y-x)
        jac = np.column_stack([-slope, rate, self.s*z-slope])
        if self.span:
            jac[:, :2] = 0

        # On each plateau d decays exponentially from the previous ramp.
        lo, hi = x-clock-dh, y+clock+dh
        k0, k1, k2, k3 = self.knots
        decay = np.where(hi < k0, np.inf,
                         np.where(hi < k2, lo-k1, lo-k3))
        d = self.d*np.exp(-np.maximum(0., decay)/self.tau_max)
        w = b-a  # rate >= 0 ppm
        # Integrate derivatives of y' or d by parts against the affine
        # displacement of the window (or its square) on the unit interval.
        change = d*dh+self.speed*clock
        error = (.5*d*(abs(self.s)+2/w)*dh**2 + 4*d*dh*clock/w
                 + 2*self.speed*clock**2/w)
        factor = self.scale*np.exp(self.s*h)
        radius = self.filter_error if nominal else self.radius
        scale = abs(self.scale) if nominal else self.scale_bound
        if radius:
            # The same complex error bounds both ends and the average.
            # Clock derivative uses the two endpoint-minus-mean terms.
            extra = radius*(1+dh*(abs(self.s)+2/w)+4*clock/w)
            return (factor*z, factor*jac, scale*change+radius,
                    scale*error+extra)
        return factor*z, factor*jac, abs(factor)*change, abs(factor)*error


def relax(filters, data, centre, half, limit, *, tangent_only=False, hulls=None, audit=None,
          proposal=None, check_assembly=False, project_drive=False, band=None):
    """Necessary joint linear fit for any solution within the requested limit."""
    if project_drive and not check_assembly:
        raise ValueError('drive projection requires checked assembly')
    count = 19 if hulls is not None else 11
    system = []
    slack = []
    for i, (pair, readings) in enumerate(zip(filters, data)):
        z, jac, change, error = map(np.concatenate, zip(*(
            ch.evaluate(centre, half, nominal=hulls is not None) for ch in pair)))
        span = np.repeat([1., 0.], [ch.windows.shape[1] for ch in pair])
        design = np.column_stack([z.real, -z.imag, span, 1-span])
        delta = readings*1e6-z.real
        shifts = tail = None
        if hulls is not None:
            # Relative port changes at the same eight material vertices.
            # Keep each column shared across all windows and both runs.
            vertices, residual = map(np.asarray, hulls[i])
            if (vertices.shape != (2, 8) or residual.shape != (2,)
                    or not np.all(np.isfinite(vertices)) or not np.all(np.isfinite(residual))
                    or np.iscomplexobj(residual) or np.any(residual < 0)):
                raise ValueError("supply eight relative corner shifts and a radius per port")
            widths = [ch.windows.shape[1] for ch in pair]
            shifts = np.repeat(vertices, widths, axis=0)
            tail = np.repeat(residual, widths)
        rows = np.zeros((len(z), count))
        rows[:, i*4:i*4+4] = design
        rows[:, 8:11] = jac.real
        if hulls is not None:
            rows[:, 11:] = (z[:, None]*shifts).real
        if check_assembly:
            if tangent_only:
                raise ValueError("assembly checking requires full constraints")
            from benchmarks.fin_clock_assembly import assemble
            projection = (jac, half, audit) if project_drive else None
            slack.extend(assemble(rows, z, span, readings, limit, change, error, shifts, tail,
                                  projection=projection))
            system.extend([rows, -rows])
            continue
        system.extend([rows, -rows])
        # Eliminate offsets by orthogonal projection. Bound drive deviation
        # from 0.5 mW (scaled to 1) before discarding bilinear products.
        projected = design[:, :2].copy()
        for group in (0, 1):
            projected[span == group] -= projected[span == group].mean(axis=0)
        if hulls is not None:
            eta = np.max(abs(shifts), axis=1)+tail
            norm = np.linalg.norm(change+eta*(abs(z)+change))
        else:
            norm = np.linalg.norm(change)
        divisor = np.linalg.svd(projected, compute_uv=False)[-1]-norm
        if divisor <= 0:
            raise ArithmeticError("box too large to constrain drive")
        radius = (np.linalg.norm(abs(delta)+limit)+norm)/divisor
        if hulls is not None:
            # For true drive D, port change u and nominal window z+d,
            # D*u*(z+d) = u*z + (D-1)*u*z + D*u*d. Only the first
            # term enters the matrix, up to the hull residual.
            error = error+(tail+radius*eta)*abs(z)+(1+radius)*eta*change
        allowance = 0. if tangent_only else error+radius*change
        slack.extend([allowance+delta, allowance-delta])
    matrix = np.vstack(system)
    equality = {} if hulls is None else dict(A_eq=[[0.]*11+[1.]*8+[0.]], b_eq=[1.])
    weights = [(0., 1.)]*(count-11)
    if band is not None:
        from benchmarks.fin_clock_partition import CORNER
        if hulls is None or not 0 <= band[0] <= band[1] <= 1:
            raise ValueError("require a material hull and valid weight band")
        weights[CORNER] = tuple(band)
    opt = linprog([0.]*count+[1.], np.column_stack([matrix, -np.ones(len(matrix))]),
                  np.concatenate(slack),
                  bounds=[(None, None)]*8+[(-t, t) for t in half]
                  + weights+[(0, None)], **equality)
    if not opt.success:
        raise ArithmeticError(opt.message)
    if proposal is not None:
        proposal["weights"] = opt.x[11:-1].tolist()
    if audit is not None:
        from benchmarks.fin_clock_lp import bracket
        lower, upper = bracket(system, slack, half, opt, band=band)
        audit.update(raw_uK=opt.fun, lower_uK=lower, upper_uK=upper)
        return lower, centre+opt.x[8:11]
    return opt.fun, centre+opt.x[8:11]


def witness(filters, data, point):
    fits = []
    for pair, readings in zip(filters, data):
        z = np.concatenate([ch.evaluate(point, np.zeros(3))[0] for ch in pair])
        span = np.repeat([1., 0.], [ch.windows.shape[1] for ch in pair])
        fits.append(fit(z/500, readings, span))
        radius = max(ch.radius for ch in pair)
        if radius:
            fits[-1]["with_error_uK"] = (fits[-1]["fitted_max_uK"]
                                          + 2*radius*np.linalg.norm(fits[-1]["drive_mW"]))
    return dict(delay_s_ppm_shift_s=point.tolist(), runs=fits,
                residual_uK=max(r.get("with_error_uK", r["fitted_max_uK"]) for r in fits))


def compare(n=4800, m=800, clocks=((.11, 0), (.13, 40)), limit=1., budget=512):
    if not np.isfinite(limit) or limit < 0 or type(budget) is not int or budget < 0:
        raise ValueError("use a finite nonnegative limit and nonnegative integer box budget")
    model = json.loads((Path(__file__).parents[1]/"examples/fin_channels.json").read_text())
    rod = model["loaded_cover"]["rod"]
    runs = model["runs"]
    frequencies = [run["frequency_Hz"] for run in runs]
    response = solve(dict(rod, kind="fin_impedance", frequency_Hz=frequencies))
    ports = (np.array(response["real_K_W"])+1j*np.array(response["imag_K_W"]))[:, 2:, 0]
    data = [target(run, i, ports[i], *clock)
            for i, (run, clock) in enumerate(zip(runs, clocks, strict=True))]
    filters = []
    for i, run in enumerate(runs):
        cells = network(rod, frequencies[i], n, m)
        filters.append([Filter(run, i, j, cells[j]) for j in (1, 0)])
    return dict(rod_cells=n, lead_cells=m, clocks=clocks, **search(filters, data, limit, budget))


def search(filters, data, limit, budget, *, hulls=None, check_lp=False, check_assembly=False,
           cover_time=False):
    """Check the prescribed two-run clock domain for supplied channel responses."""
    centre = np.array([.12, 20., 0.])
    half = np.array([.02, 20., .5])
    if cover_time:
        from benchmarks.fin_clock_cover import children, feasible, root
        centre, half = root()
    best = witness(filters, data, centre)
    if best["residual_uK"] > limit:
        _, seed = relax(filters, data, centre, half, limit, tangent_only=True)
        candidate = witness(filters, data, feasible(seed) if cover_time else seed)
        best = min(best, candidate, key=lambda x: x["residual_uK"])
    stack = [(centre, half)]
    excluded = []
    visited = 0
    audits = []
    while stack and visited < budget and best["residual_uK"] > limit:
        c, r = stack.pop()
        visited += 1
        audit = {} if check_lp else None
        lower, point = relax(filters, data, c, r, limit, hulls=hulls, audit=audit,
                             check_assembly=check_assembly)
        if check_lp:
            audits.append(dict(centre=c.tolist(), half_width=r.tolist(), **audit))
        if lower > limit+1e-6:
            excluded.append(dict(centre=c.tolist(), half_width=r.tolist(), lp_uK=lower))
            continue
        sample = witness(filters, data, feasible(point) if cover_time else point)
        if sample["residual_uK"] < best["residual_uK"]:
            best = sample
        axis = np.argmax(r*np.array([1., .00035, .15]))
        if cover_time:
            stack.extend(children(c, r, axis))
            continue
        step = np.zeros(3)
        step[axis] = r[axis]/2
        stack.extend([(c-step, r-step), (c+step, r-step)])
    return dict(**(dict(audits=audits) if check_lp else {}), limit_uK=limit,
                centre=centre.tolist(), half_width=half.tolist(), best=best,
                visited=visited, excluded=len(excluded), pending=len(stack),
                leaves=excluded, remaining=[(c.tolist(), r.tolist()) for c, r in stack],
                smallest_excluded_lp_uK=min((x["lp_uK"] for x in excluded), default=None))


if __name__ == "__main__":
    print(json.dumps([compare(n, m, clocks) for n, m in ((1200, 200), (4800, 800))
                      for clocks in (((.12, 20), (.12, 20)), ((.11, 0), (.13, 40)))],
                     allow_nan=False))
