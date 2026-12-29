"""Bound Newmark and sampling errors on the same segmented instrument clock."""
import argparse
import json

import numpy as np

from os_physics.base_response import sparse_history
from os_physics.solid_gauges import _samples
from .base_band import experiment
from .base_piecewise import arms


def mode(w2, slope, mass, stiffness):
    """Closed form for x'' + c x' + w² x = -2.5 (1 + slope*t)."""
    decay = (mass+stiffness*w2)/2
    if not 0 <= decay < np.sqrt(w2):
        raise ValueError("expected an underdamped mode")
    pole = complex(-decay, np.sqrt(w2-decay**2))
    b = -2.5*slope/w2
    a = (-2.5-2*decay*b)/w2
    amplitude = complex(-a, (b+decay*a)/pole.imag)

    def response(t, tau):
        # Filter each term separately and cancel the initial output.
        z = amplitude/(1+tau*pole)
        forced = a+b*(t-tau)+(z*np.exp(pole*t)).real
        return forced-(a-b*tau+z.real)*np.exp(-t/tau) if tau else forced

    return response, abs(amplitude*pole**2)


def audit(steps=32, count=3, delay_s=.006, cuts_s=(.02, .03, .05),
          offset_s=.001, ppm=2000., panels=64, tolerance=1e-6, slope_m_s3=0.,
          mass_per_s=0., stiffness_s=0.):
    """Signed errors relative to the exact three-mode nominal sampled difference."""
    if (type(count) is not int or count not in (2, 3) or type(panels) is not int
            or panels < 1 or not 0 <= ppm < 1e6 or not 0 <= offset_s < np.inf
            or not 0 <= tolerance < np.inf):
        raise ValueError("need 2 or 3 modes, positive panels and valid clock and tolerance")
    case = experiment(steps, delay_s, .012, count)
    case.update(base_m_s2=[[1+slope_m_s3*t]*3 for t in case["times_s"]],
                mass_per_s=mass_per_s, stiffness_s=stiffness_s)
    case.pop("count")
    case.pop("pairs")
    gauges = case.pop("gauges")
    response = sparse_history(**case, observe=[3])
    u = np.asarray(response["relative_m"])[:, 0]
    knots = np.asarray(case["times_s"])
    offsets = np.linspace(-offset_s, offset_s, panels+1)
    squares = (4000., 12000.)
    modes_exact = {w2: mode(w2, slope_m_s3, mass_per_s, stiffness_s) for w2 in squares}

    def exact(t, tau, w2):
        return modes_exact[w2][0](t, tau)

    channels = []
    reference = 0.
    for axis, (sign, name) in enumerate(((-1, "xz"), (1, "yz"))):
        spec = gauges[name]
        t = np.asarray(spec["sample_times_s"])
        tau = spec["readout"]["tau_s"]
        sensitivity = arms(t, cuts_s)*1e-6
        radius = np.abs(sensitivity).sum(axis=1)*ppm
        if np.any(t-offset_s-radius < knots[0]) or np.any(t+offset_s+radius > knots[-1]):
            raise ValueError("segmented clock leaves shutter")
        factor = np.mean(radius**2)/2 + np.max(np.diff(offsets))**2/8
        # In this unit tetrahedron x,y shear and z compression are uncoupled.
        # The diagonal projection halves each retained displacement.
        newmark = .5*(u[:, axis] + (u[:, 2] if count == 3 else 0.))
        interpolated = .5*sum(exact(knots, 0., w2) for w2 in squares[:count-1])
        reference += sign*.5*sum(exact(t, tau, w2).mean() for w2 in squares)
        channels.append((sign, t, tau, sensitivity, factor, newmark, interpolated))

    def enclose(numerical, linear, modes, constant=0.):
        """Bound a signed combination before optimizing the clock parameters."""
        center = np.full(len(offsets), constant, dtype=float)
        gradient = np.zeros((len(offsets), len(cuts_s)+1))
        error = 0.
        records = []

        def evaluate(record, tau, at):
            data = _samples(record, at.ravel())
            y = np.asarray(data["indicated_strain"]).reshape(at.shape)
            x = np.asarray(data["strain"]).reshape(at.shape)
            for weight, w2 in zip(modes, squares):
                if weight:
                    y += .5*weight*exact(at, tau, w2)
                    x += .5*weight*exact(at, 0., w2)
            return y, (x-y)/tau

        for sign, t, tau, sensitivity, factor, newmark, interpolated in channels:
            signal = numerical*newmark + linear*interpolated
            record = dict(times_s=knots, strain=signal,
                          readout=dict(initial_strain=0., tau_s=tau))
            records.append((sign, t, tau, sensitivity, record))
            values, slopes = evaluate(record, tau, t+offsets[:, None])
            center += sign*values.mean(axis=1)
            gradient += sign*(slopes @ sensitivity)/len(t)
            # Between knots the filtered linear trace has exponentially
            # decaying curvature. For analytic modes the filter has
            # gain <=1 on acceleration because x(0)=x'(0)=0.
            states = np.asarray(_samples(record, knots)["indicated_strain"])
            curvature = np.max(abs(np.diff(signal)/np.diff(knots)
                                   - (signal[:-1]-states[:-1])/tau))/tau
            analytic = .5*sum(abs(weight)*modes_exact[w2][1]
                              for weight, w2 in zip(modes, squares))
            error += factor*(curvature + analytic)

        row = dict(bound=float(error), enclosure=[])
        span = ppm*np.abs(gradient).sum(axis=1)
        for sense, label in ((-1, "min"), (1, "max")):
            i = np.argmax(sense*center+span)
            row["enclosure"].append(float(center[i]+sense*(span[i]+error)))
            rates = sense*ppm*np.sign(gradient[i])
            value = constant
            for sign, t, tau, sensitivity, record in records:
                at = t+offsets[i]+sensitivity @ rates
                value += sign*evaluate(record, tau, at)[0].mean()
            row[label] = dict(offset_s=float(offsets[i]), rates_ppm=rates.tolist(),
                              strain=float(value))
        return row

    axial = int(count == 3)
    terms = dict(integration=enclose(1, -1, (0, 0)),
                 interpolation=enclose(0, 1, (-1, -axial)),
                 truncation=enclose(0, 0, (0, axial-1)),
                 clock=enclose(0, 0, (1, 1), -reference))
    numerical = enclose(1, 0, (-1, -1))
    total = enclose(1, 0, (0, 0), -reference)
    separate = np.sum([term["enclosure"] for term in terms.values()], axis=0)
    low, high = total["enclosure"]
    return dict(steps=steps, count=count, delay_s=delay_s, cuts_s=list(cuts_s),
                offset_s=offset_s, ppm=ppm, panels=panels, tolerance=tolerance,
                slope_m_s3=slope_m_s3, mass_per_s=mass_per_s, stiffness_s=stiffness_s,
                nominal_strain=float(reference), terms=terms, numerical=numerical,
                total=total, separate_sum=separate.tolist(),
                decision="within" if max(abs(low), abs(high)) <= tolerance else
                "exceeds" if low > tolerance or high < -tolerance else "unresolved")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--steps", type=int, nargs="+", default=[16, 32, 64, 128])
    parser.add_argument("--count", type=int, choices=(2, 3), default=3)
    parser.add_argument("--delay-s", type=float, default=.006)
    parser.add_argument("--cuts-s", nargs="*", type=float, default=[.02, .03, .05])
    parser.add_argument("--offset-s", type=float, default=.001)
    parser.add_argument("--ppm", type=float, default=2000.)
    parser.add_argument("--panels", type=int, default=64)
    parser.add_argument("--tolerance", type=float, default=1e-6)
    parser.add_argument("--slope-m-s3", type=float, default=0.)
    parser.add_argument("--mass-per-s", type=float, default=0.)
    parser.add_argument("--stiffness-s", type=float, default=0.)
    options = vars(parser.parse_args())
    for n in options.pop("steps"):
        print(json.dumps(audit(steps=n, **options), allow_nan=False))
