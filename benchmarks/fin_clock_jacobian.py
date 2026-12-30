"""Pointwise error in complex clock responses and their three derivatives."""
from fractions import Fraction as Q

import numpy as np

from benchmarks.fin_clock_domain import Filter
from benchmarks.fin_clock_filter import _advance, _norm, _series, _value, audit
from benchmarks.fin_clock_lp import _round
from benchmarks.fin_clock_residual import integrate
from benchmarks.fin_clock_window import Primitive
from benchmarks.fin_joint_clock import channel


def _product(a, b):
    return a[0]*b[0]-a[1]*b[1], a[1]*b[0]+a[0]*b[1]


def _rotation(frequency, shift):
    pi = Q("3.1415926535897932384626433832795028841971")
    omega = 2*pi*frequency
    width = 2*frequency/Q(10**40)
    turns = frequency*shift
    turns -= round(turns)
    terms, tail = _series((Q(1), Q()), 2*pi*turns, 48)
    phase, error = _advance(terms)
    return omega, width, phase, error+tail+2*abs(turns)/Q(10**40)


class Check:
    """Use a fixed binary complex port. No spatial error allowance here."""

    def __init__(self, run, index, span, port):
        self.filt = filt = Filter(run, index, span, port, integrator=integrate)
        self.frequency = Q(run["frequency_Hz"])
        self.port = tuple(500*x for x in _value(port))
        _, _, settings = channel(run, index, span, 0., 0., 0.)
        self.primitive = Primitive(filt.edges, filt.pieces)
        result = audit(run["frequency_Hz"], filt.edges, *np.array(settings).T, filt.pieces)
        self.radius = Q(result["state"])

    def errors(self, centre):
        delay, ppm, shift = map(Q, centre)
        omega, dw, phase, uncertainty = _rotation(self.frequency, shift)
        factor = _product(self.port, phase)
        z, jac = self.filt.evaluate(centre, np.zeros(3))[:2]

        def bound(trial, radius, computed):
            expected = _product(factor, trial)
            defect = _norm([x-y for x, y in zip(_value(computed), expected)])
            return _round(defect+_norm(self.port)*(radius+uncertainty*_norm(trial)), 1)

        rows = []
        for (a, b), value, derivative in zip(self.filt.windows.T, z, jac, strict=True):
            a, b = Q(a), Q(b)
            x, y = a-shift, b-shift
            if not self.filt.span:
                x += a*ppm/10**6-delay
                y += b*ppm/10**6-delay
            w = y-x
            if w <= 0:
                raise ValueError("positive transformed exposure required")
            left, start = self.primitive(x)
            right, stop = self.primitive(y)
            mean = [(s-t)/w for s, t in zip(stop, start)]
            slope = [(s-t)/w for s, t in zip(right, left)]
            shift_slope = [-omega*mean[1]-slope[0], omega*mean[0]-slope[1]]
            r = self.radius
            shift_radius = r*(omega+dw+2/w)+dw*_norm(mean)
            if self.filt.span:
                delay_error, rate_error = (_round(_norm(_value(x)), 1) for x in derivative[:2])
            else:
                rate = [(b*(v-m)-a*(u-m))/(10**6*w) for u, v, m in zip(left, right, mean)]
                delay_error = bound([-v for v in slope], 2*r/w, derivative[0])
                rate_error = bound(rate, 2*r*(abs(a)+abs(b))/(10**6*w), derivative[1])
            rows.append([bound(mean, r, value), delay_error, rate_error,
                         bound(shift_slope, shift_radius, derivative[2])])
        return np.array(rows)


if __name__ == "__main__":
    import json
    from pathlib import Path

    model = json.loads((Path(__file__).parents[1]/"examples/fin_channels.json").read_text())
    for i, run in enumerate(model["runs"]):
        control = Check(run, i, 1, 1.-.5j)
        print(run["frequency_Hz"], control.errors([.12, 20., .25]).max(axis=0))
