"""Rational state and integral of the polynomial clock filter trial."""
from bisect import bisect_left, bisect_right
from fractions import Fraction as Q

import numpy as np

from benchmarks.fin_clock_filter import _norm, _value, audit
from benchmarks.fin_clock_lp import _round


class Primitive:
    """Reintegrate the trial on exact substeps, ignoring stored area data."""

    def __init__(self, edges, pieces):
        self.starts, self.cells = [], []
        self.end = Q(edges[-1])
        prefix = (Q(), Q())
        for a, b, piece in zip(edges[:-1], edges[1:], pieces, strict=True):
            step = (Q(b)-Q(a))/piece.coef.shape[1]
            if step <= 0:
                raise ValueError("increasing ramp edges required")
            for i, row in enumerate(piece.coef.T):
                self.starts.append(Q(a)+i*step)
                field = list(map(_value, row))
                self.cells.append((prefix, step, field))
                prefix = tuple(x+step*sum(v[k]/j for j, v in enumerate(field, 1))
                               for k, x in enumerate(prefix))

    def __call__(self, time):
        i = bisect_right(self.starts, time)-1
        if i < 0 or time > self.end:
            raise ValueError("time outside filter trial")
        prefix, step, field = self.cells[i]
        t = (Q(time)-self.starts[i])/step
        state, area = [], []
        for k in (0, 1):
            y, integral = Q(), Q()
            for j in reversed(range(len(field))):
                y = t*y+field[j][k]
                integral = t*integral+field[j][k]/(j+1)
            state.append(y)
            area.append(prefix[k]+step*t*integral)
        return state, area


def probe(frequency, edges, gain, tau, pieces, windows):
    """Check direct state and mean evaluations at unshifted binary times."""
    primitive = Primitive(edges, pieces)
    state = Q(audit(frequency, edges, gain, tau, pieces)["state"])

    def endpoint(t):
        i = bisect_left(edges[1:-1], t)
        y, integral = primitive(Q(t))
        raw, area = pieces[i](np.array([t]))[:, 0]
        defect = _norm([a-b for a, b in zip(y, _value(raw))])
        return defect, integral, area

    rows = []
    for a, b, *_ in windows:
        if b <= a:
            raise ValueError("positive exposure duration required")
        left, start, x = endpoint(a)
        right, stop, y = endpoint(b)
        trial = [(s-t)/(Q(b)-Q(a)) for s, t in zip(stop, start)]
        residual = _norm([v-w for v, w in zip(trial, _value((y-x)/(b-a)))])
        rows.append(dict(endpoint_defect=_round(max(left, right), 1),
                         mean_defect=_round(residual, 1),
                         endpoint_bound=_round(max(left, right)+state, 1),
                         mean_bound=_round(residual+state, 1)))
    return rows


if __name__ == "__main__":
    import json
    from pathlib import Path

    from benchmarks.fin_clock_domain import Filter
    from benchmarks.fin_clock_residual import integrate
    from benchmarks.fin_joint_clock import channel

    model = json.loads((Path(__file__).parents[1]/"examples/fin_channels.json").read_text())
    for i, run in enumerate(model["runs"]):
        f = run["frequency_Hz"]
        windows, _, settings = channel(run, i, 1, 0., 0., 0.)
        filt = Filter(run, i, 1, 1., integrator=integrate)
        g, u = np.array(settings).T
        rows = probe(f, filt.edges, g, u, filt.pieces, windows)
        print(f, {key: max(row[key] for row in rows) for key in rows[0]})
