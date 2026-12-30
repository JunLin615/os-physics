"""Two-run necessary test using audited filter and material timing boxes."""
from collections import deque
from fractions import Fraction as Q
import json
from pathlib import Path

import numpy as np

from benchmarks.fin_clock_cover import children, root
from benchmarks.fin_clock_domain import relax
from benchmarks.fin_clock_hull import audited_hull
from benchmarks.fin_clock_jacobian import Check
from benchmarks.fin_clock_lp import _round
from benchmarks.fin_clock_space import _sqrt
from benchmarks.fin_joint_clock import channel, target
from os_physics import solve


def _decay(x):
    """Upper bound for exp(-x) on x >= 0."""
    term = total = Q(1)
    for i in range(1, 25):
        term *= x/i
        total += term
    return 1/total


class Enclosure:
    """All timing errors for the computed nominal reference port."""

    def __init__(self, run, index, span, port):
        self.check = Check(run, index, span, port)
        self.windows = self.check.filt.windows
        self.span = span
        _, knots, settings = channel(run, index, span, 0., 0., 0.)
        self.knots = list(map(Q, knots))
        gain, tau = (list(map(Q, row)) for row in zip(*settings))
        self.peak, self.tau = max(gain), max(tau)
        self.scale = _sqrt(sum(x*x for x in self.check.port))
        self.omega = 2*Q("3.1415926535897932384626433832795028841972")*self.check.frequency
        self.d = Q()
        for j, (a, b) in enumerate(zip(self.knots, self.knots[1:])):
            dt = b-a
            du, dg = abs(tau[j+1]-tau[j]), abs(gain[j+1]-gain[j])
            if dt <= du:
                raise ValueError("time constant slope must have modulus below one")
            self.d = max(self.d, (du*self.omega*self.peak+dg)/(dt-du))
        self.speed = self.omega*self.peak+self.d

    def evaluate(self, centre, half, *, nominal=True):
        if not nominal:
            raise ValueError("use the shared material hull for spatial errors")
        delay, ppm, shift = map(Q, centre)
        dd, dp, dh = map(Q, half)
        if min(dd, dp, dh) < 0 or ppm < dp:
            raise ValueError("require nonnegative half widths and clock rate correction")
        z, jac = self.check.filt.evaluate(centre, half)[:2]
        # All material bands at this box use the same certified timing errors.
        key = tuple(centre)
        if getattr(self, "_centre", None) != key:
            self._errors = self.check.errors(centre)
            self._centre = key
        errors = self._errors
        change, remainder = [], []
        k0, k1, k2, k3 = self.knots
        for (a, b), row in zip(self.windows.T, errors, strict=True):
            a, b = Q(a), Q(b)
            width = b-a
            clock = Q() if self.span else dd+max(abs(a), abs(b))*dp/10**6
            lo, hi = a-shift-clock-dh, b-shift+clock+dh
            if not self.span:
                lo += a*ppm/10**6-delay
                hi += b*ppm/10**6-delay
            d = self.d
            if hi <= k0:
                d = Q()
            elif k1 <= lo and hi <= k2:
                d *= _decay((lo-k1)/self.tau)
            elif lo >= k3:
                d *= _decay((lo-k3)/self.tau)
            v = d*dh+self.speed*clock
            r = (d*(self.omega+2/width)*dh**2/2+4*d*dh*clock/width
                 +2*self.speed*clock**2/width)
            error = Q(row[0])+sum(Q(e)*Q(h) for e, h in zip(row[1:], half, strict=True))
            change.append(_round(self.scale*v+Q(row[0]), 1))
            remainder.append(_round(self.scale*r+error, 1))
        return z, jac, np.array(change), np.array(remainder)

    def target_error(self, clock, readings, nominal):
        z, _, change, _ = self.evaluate([*clock, 0.], np.zeros(3))
        return max(abs(Q(x.real)-Q(y)*10**6)+Q(v)+500*self.peak*Q(nominal)
                   for x, y, v in zip(z, readings, change, strict=True))


def exclude(ppm="65", budget=128, *, normalize_drive=False, project_drive=False, order="depth",
            partition=False):
    """Return checked leaves and every unfinished box. No trial search."""
    if type(partition) is not bool:
        raise ValueError("partition must be boolean")
    if partition:
        from benchmarks.fin_clock_partition import bands, summarize
        groups = {part["weight"][0]: [] for part in bands()}
    if order not in ("depth", "breadth"):
        raise ValueError("choose depth or breadth order")
    if type(project_drive) is not bool:
        raise ValueError('project_drive must be boolean')
    if type(normalize_drive) is not bool:
        raise ValueError("normalize_drive must be boolean")
    if type(budget) is not int or budget < 0:
        raise ValueError("nonnegative integer box budget required")
    relative = _round(Q(ppm)/10**6, 1)
    model = json.loads((Path(__file__).parents[1]/"examples/fin_channels.json").read_text())
    rod = model["loaded_cover"]["rod"]
    runs = model["runs"]
    frequencies = [run["frequency_Hz"] for run in runs]
    response = solve(dict(rod, kind="fin_impedance", frequency_Hz=frequencies))
    reference = (np.array(response["real_K_W"])+1j*np.array(response["imag_K_W"]))[:, 2:, 0]
    filters, data, hulls = [], [], []
    allowance = Q()
    for i, (run, clock) in enumerate(zip(runs, ((.11, 0.), (.13, 40.)), strict=True)):
        tails = dict.fromkeys(groups) if partition else None
        z, nominal, _, _, vertices, residual = audited_hull(rod, frequencies[i], relative,
                                                           tails=tails)
        if partition:
            for low, tail in tails.items():
                columns = vertices
                if normalize_drive:
                    from benchmarks.fin_clock_ratio import normalize
                    columns, tail = normalize(vertices, tail)
                groups[low].append((columns[[1, 0]], tail[[1, 0]]))
        if normalize_drive:
            from benchmarks.fin_clock_ratio import normalize
            vertices, residual = normalize(vertices, residual)
        hulls.append((vertices[[1, 0]], residual[[1, 0]]))
        readings = target(run, i, reference[i], *clock)
        data.append(readings)
        pair = []
        start = 0
        for j in (1, 0):
            ch = Enclosure(run, i, j, z[j])
            stop = start+ch.windows.shape[1]
            allowance = max(allowance, ch.target_error(clock, readings[start:stop], nominal[j]))
            start = stop
            pair.append(ch)
        filters.append(pair)
    limit = _round(1+allowance, 1)

    def check(c, r, row):
        relax(filters, data, c, r, limit, hulls=hulls, audit=row, check_assembly=True,
              project_drive=project_drive)
        # Only spend extra LPs on near-threshold boxes. The ordinary
        # full simplex is still a valid relaxation on all other boxes.
        if partition and 0 <= Q(limit)+Q(1, 10**6)-Q(row["lower_uK"]) <= Q(1, 1000):
            parts = list(bands())
            for part in parts:
                a = part["weight"][0]
                relax(filters, data, c, r, limit, hulls=groups[a], audit=part,
                      check_assembly=True, project_drive=project_drive, band=part["weight"])
            original = {k: row.pop(k) for k in list(row) if k not in ("centre", "half_width")}
            row.update(full_simplex=original, parts=parts, **summarize(parts))

    return dict(relative=relative, normalize_drive=normalize_drive, project_drive=project_drive,
                target_uK=_round(allowance, 1), **({"partition": True} if partition else {}),
                **_search(check, limit, budget, order))


def _search(check, limit, budget, order):
    boxes = deque([root()])
    take = boxes.pop if order == "depth" else boxes.popleft
    leaves, audits = [], []
    while boxes and len(audits) < budget:
        c, r = take()
        row = dict(centre=c.tolist(), half_width=r.tolist())
        check(c, r, row)
        audits.append(row)
        if Q(row["lower_uK"]) > Q(limit)+Q(1, 10**6):
            leaves.append(row)
        else:
            axis = np.argmax(r*np.array([1., .00035, .15]))
            boxes.extend(children(c, r, axis))
    return dict(order=order, limit_uK=limit,
                visited=len(audits), excluded=len(leaves), pending=len(boxes), audits=audits,
                smallest_excluded_lp_uK=min((x["lower_uK"] for x in leaves), default=None),
                remaining=[(c.tolist(), r.tolist()) for c, r in boxes])


if __name__ == "__main__":
    print(json.dumps(exclude(), allow_nan=False))
